"""Join P2.7.4 frames to the exact checked solute topology and original docking labels."""
import csv,gzip,re
from itertools import islice
from types import SimpleNamespace
import numpy as np
from rdkit import Chem
import finish274 as audit,quality244 as qc
from mw import read,require,sha
from poses import csvrows,validate_xyz
from stereo_map import labels,stereo

w=audit.w
SIZES=(3836,2171,1541,42)
CHAIN='BCDL'
TYPES=['Protein_chain_'+k for k in 'BCD']+['LIG']
N=sum(SIZES)
P=N-42
DEFAULT=('protein','pocket','ligand')
FITS={'protein':'Backbone','pocket':'Pocket_Backbone','ligand':'LIG_Heavy',
      'ca':'C_alpha','chain-B':'Backbone_B','chain-C':'Backbone_C','chain-D':'Backbone_D',
      'docking':'Pocket_Backbone'}


def sources(root,checked,dry):
    doc=audit.verify(root)
    prev=w.r.src.sealed(checked)
    orig=w.r.src.sealed(dry)
    require(sha(checked/'manifest.json')==doc['inputs']['checked'] and
            prev['schema']==w.r.prod.SCHEMA and prev['mode']=='SYNTHETIC' and
            prev['plan']['schedule']==doc['clock'] and prev['plan']['route']==doc['route'] and
            not any(prev[k] for k in ('mdrun','permit_execution','compiled_steps','formal_tpr')) and
            sha(dry/'manifest.json')==prev['plan']['inputs']['dry'] and orig['mode']=='3ABV BCD dry preview',
            'Mismatched P2.7.1 topology, clock or P2.4 dry reference')
    require(doc['accepted'],'No eligible P2.7.4 member. Need full synthetic coverage and quality clearance')
    return doc


def selections(rows,fit,custom):
    groups={'Protein_LIG':np.arange(N),'Protein':np.arange(P),'LIG':np.arange(P,N)}
    def select(test):
        return np.asarray([i for i,r in enumerate(rows) if test(r)],int)
    for ch in 'BCD':
        groups['Chain_'+ch]=select(lambda r:r['chain']==ch)
        groups['Backbone_'+ch]=select(lambda r:r['chain']==ch and r['atom'] in ('N','CA','C'))
    groups['Backbone']=np.concatenate([groups['Backbone_'+k] for k in 'BCD'])
    groups['C_alpha']=select(lambda r:r['chain']!='L' and r['atom']=='CA')
    for suffix,h in [('Heavy',False),('H',True)]:
        groups['LIG_'+suffix]=select(lambda r:r['chain']=='L' and (r['element']=='H')==h)
    def key(r):
        return r['chain']+':'+r['resid']
    baseline={key(rows[i]) for i in fit}
    keys=set(custom or baseline)
    require(len(keys)==len(custom or baseline) and all(re.fullmatch('[BCD]:[1-9][0-9]*',k) for k in keys),
            'Use unique chain:resid labels, e.g. B:173')
    pocket=select(lambda r:key(r) in keys)
    group=groups['Backbone']
    fixed=np.array([i for i in group if key(rows[i]) in baseline])
    current=np.array([i for i in group if key(rows[i]) in keys],int)
    require(len(fixed)==54 and np.array_equal(fixed,fit) and len(current)==3*len(keys) and
            len(group)==1437 and len(groups['C_alpha'])==479 and len(groups['LIG_H'])==16,
            'Incomplete fixed selections, changed order or unknown residue')
    groups.update(Pocket=pocket,Pocket_Backbone=current,Original_Pocket_Backbone=fixed,
        Pocket_Heavy=np.array([i for i in pocket if rows[i]['element']!='H']))
    return groups,sorted(keys,key=lambda s:(s[0],int(s[2:])))


def context(root,checked,dry,n,doc,custom=None):
    s=doc['members'][n]
    d=root/n
    f=checked/n
    info=read(d/'handoff.json')
    require(n in doc['accepted'] and s['synthetic_analysis'] and info['scope']=='SYNTHETIC_SOLUTE_ONLY'
            and info['synthetic_analysis'] and s['terminal'] and s['identity']==read(f/'result.json')['identity']
            and sha(f/'dump.txt.gz')==s['tpr_dump_sha256'] and sha(f/'system-map.csv.gz')==sha(d/'system-map.csv.gz'),
            'No verified synthetic solute input for '+n)
    rows=csvrows(dry/n/'system-map.csv')
    with gzip.open(d/'system-map.csv.gz','rt',encoding='utf-8-sig',newline='') as fp:
        sysrows=list(islice(csv.DictReader(fp),N))
    require(len(rows)==len(sysrows)==N and all(all(r[k]==v[k] for k in r.keys() & v.keys())
        for r,v in zip(rows,sysrows)),'Mismatch between dry pose and global map')
    with np.load(d/'solute.npz',allow_pickle=False) as npz:
        ref=npz['reference_A']
        fit=npz['fit_rows']-1
        groups,keys=selections(rows,fit,custom)
        require(np.array_equal(npz['backbone_rows'],groups['Backbone']+1) and
                np.array_equal(npz['heavy_rows'],groups['LIG_Heavy']+1) and fit.tolist()==
                [i-1 for i in info['fit_rows']],'Selection differs from sealed source')
    # The nominal production origin is separate from the first sampled frame.
    text=qc.ev.archive(f/'start.g96.gz').splitlines()
    x0=np.array([[float(v[j:j+15]) for j in (24,39,54)] for v in text[4:4+N]])*10
    box0=np.array(text[-2].split(),float)[[0,3,4,5,1,6,7,8,2]].reshape(3,3)*10
    d0=(ref-x0)@np.linalg.inv(box0)
    require(np.max(abs(d0-np.rint(d0)))<1e-7,'Wrong production reference')
    dock=np.array([[r[k+'_A'] for k in 'xyz'] for r in rows],float)
    mol=Chem.MolFromMolBlock((d/'original-pose.sdf').read_text('utf8').split('$$$$')[0],removeHs=False)
    require(mol is not None and mol.GetNumAtoms()==42 and
        np.max(abs(dock[P:]-mol.GetConformer().GetPositions()))<.00006 and
        labels(stereo(mol))=={'13':n[0]} and all(r['element']==v.GetSymbol()
            for r,v in zip(rows[P:],mol.GetAtoms())),'Docking coordinates, elements or stereo differ')
    mol=stereo(mol)
    validate_xyz(mol,ref[P:])
    parts=qc.ev.blocks(qc.ev.archive(f/'dump.txt.gz'))
    templates=qc.ev.templates(qc.ev.archive(f/'expanded.txt.gz'),TYPES)
    mass=[]
    start=0
    for block,key,sz,ch in zip(parts[1:5],TYPES,SIZES,CHAIN):
        t=templates[key]
        m=np.array(re.findall(r'ptype=\s*\w+,\s*m=\s*([^,]+),',block),float)
        atom_names=re.findall(r'atom\[\d+\]=\{name="([^"]+)"',block)
        require('name="'+key+'"' in block and len(t)==len(m)==len(atom_names)==sz and np.all(m>0) and
            np.allclose(m,[float(v[7]) for v in t],rtol=1e-5),'Missing or changed atom masses '+key)
        for i,v in enumerate(t):
            r=rows[start+i]
            require(int(r['system_row'])==start+i+1 and r['chain']==ch and
                r['local_row']==v[0]==str(i+1) and v[2:5]==[r['resid'],r['residue'],r['atom']]
                and atom_names[i]==r['atom'] and (ch!='L' or float(v[6])==0.),'Topology row '+str(start+i+1))
        mass.extend(m)
        start+=sz
    # Constrained X-H bonds no longer appear in the production BONDS list.
    heavy,_=qc.parameterized(parts,'BONDS','b0A')
    constr,_=qc.parameterized(parts,'CONSTR','dA')
    edges=np.vstack([heavy,constr])
    adj=[set() for _ in rows]
    for i,j in edges:
        require(0<=i<N and 0<=j<N and i!=j and j not in adj[i] and rows[i]['chain']==rows[j]['chain'],
                'Cross-chain or duplicate covalent bond')
        adj[i].add(j)
        adj[j].add(i)
    h=np.array([i for i,r in enumerate(rows) if r['element']=='H'])
    par=np.array([int(rows[i]['parent_system'])-1 for i in h])
    require(len(constr)==len(h)==3812 and all(adj[i]=={j} and rows[j]['element']!='H' for i,j in zip(h,par))
            and {tuple(sorted(v)) for v in constr}=={tuple(sorted(v)) for v in zip(h,par)} and
            all(adj[i+P]=={j.GetIdx()+P for j in atom.GetNeighbors()} for i,atom in enumerate(mol.GetAtoms())),
            'Constraint, hydrogen parent or ligand graph mismatch')
    return SimpleNamespace(name=n,rows=rows,groups=groups,keys=keys,ref=ref,dock=dock,box0=box0,
        mass=np.array(mass),edges=edges,adj=adj,h=h,par=par,mol=mol,clock=doc['clock'],
        status=s,identity=s['identity'],ligand=csvrows(d/'atoms.csv'))


def ndx(groups):
    out=[]
    for k,ids in groups.items():
        out.append('[ '+k+' ]')
        for j in range(0,len(ids),15):
            out.append(' '.join(str(int(i)+1) for i in ids[j:j+15]))
    return '\n'.join(out)+'\n'

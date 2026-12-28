"""Join sealed 3ABV production to continuous-image solute frames in angstrom."""
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from rdkit import Chem
import assets_live_md as assets
import runner_live_md as run
import groups281 as groups
import pbc281 as pbc
from geometry243 import coords
from stereo_map import labels, stereo
from poses import csvrows, validate_xyz
from mw import read, require, save, sha, table

N, P = groups.N, groups.P
POCKET = ('B:169 B:170 B:172 B:173 B:216 B:218 C:29 C:30 C:33 C:34 C:35 '
          'C:39 C:42 C:43 C:46 C:47 D:90 D:91').split()


def proof(md, raw, name):
    require(name in assets.MEMBERS, 'Unexpected member')
    doc = read(md/'evidence.json')
    run.approved(doc, md/'evidence.json', md/'review-used.json')
    source, d = md/name, raw/name
    member = doc['members'][name]
    seal = read(source/'prod-pass.json')
    src = read(d/'handoff.json')
    tr = src['trajectory']
    require(seal['member']==src['member']==name and seal['stage']=='prod' and
            seal['signature']['evidence']==sha(md/'evidence.json') and
            seal['signature']['review']==sha(md/'review-used.json') and
            src['source_run']==sha(source/'prod-pass.json') and src['selection']=='Protein_LIG'
            and src['raw_pbc'] is True, 'Unverified production lineage')
    for k,h in src['files'].items():
        require(Path(k).name==k and not (d/k).is_symlink() and run.digest(d/k)==h and
                (k not in member['files'] or h==member['files'][k]), 'Altered extraction '+k)
    needed = ['pose.sdf','protein-map.csv','charge-map.csv','complex.gro','complex.top',
              'ligand.itp','ligand_types.itp','chain_B.itp','chain_C.itp','chain_D.itp',
              'solute.xtc','solute.tpr','solute.gro','expanded.top','production-topology.txt.gz']
    require(set(needed)<=src['files'].keys() and src['files']['pose.sdf']==member['sha256'],
            'Raw solute inputs missing')
    spec = member['protocol']['prod']['mdp']
    first,last = run.step_clock(spec)
    require(spec['nsteps']==50000000 and spec['dt']==.002 and spec['nstxout-compressed']==5000 and
            tr==run.xtc_index(d/'solute.xtc', N,first,last,5000) and tr['frames']==10001 and
            all(seal['report']['trajectory'][k]==tr[k] for k in ('frames','start_ps','end_ps','dt_ps')),
            'Incorrect production clock or truncated XTC')
    return first, tr['frames']


def context(d, name, first, count, *, preview=False):
    """Build groups directly from the transferred ITPs and original poses."""
    lig = csvrows(d/'charge-map.csv')
    rec = csvrows(d/'protein-map.csv')
    mol = stereo(Chem.MolFromMolBlock((d/'pose.sdf').read_text('utf8').split('$$$$')[0],removeHs=False))
    require(len(rec)==P and len(lig)==42 and labels(mol)=={'13':name[0]} and
            mol.GetNumAtoms()==42 and all(v['molecule']==name for v in lig), 'Incorrect pose or stereochemistry')
    rows, edges = [], []
    for chain, size, molecule in zip(groups.CHAIN,groups.SIZES,groups.TYPES):
        offset = len(rows)
        islig = chain=='L'
        top = assets.sections(d/('ligand.itp' if islig else 'chain_'+chain+'.itp'))
        require(len(top['atoms'])==size and top['moleculetype']==[[molecule,'3']], 'Wrong component')
        for j,t in enumerate(top['atoms'],1):
            ix = offset+j
            v = lig[j-1] if islig else rec[ix-1]
            if islig:
                parent = str(P+int(v['parent_row'])) if v['parent_row'] else ''
                element = mol.GetAtomWithIdx(j-1).GetSymbol()
                require(t[2:4]==['1','LIG'] and t[1].startswith('PYD_') and v['member_row']==str(j)
                        and v['element']==element and v['atom']==element+str(j) and
                        float(t[6])==float(v['resp2_e']), 'Incorrect ligand charge/name at '+str(j))
                v.update(parent_system=parent, dump_index=str(ix-1), itp_row=str(j),
                         mode='preview' if preview else 'production',
                         charge_source='MARKER' if preview else 'RESP2(0.5)')
            else:
                parent = v['parent_system']
                require(v['chain']==chain and v['chain_row']==str(j) and
                        t[1:4]==[v['atom_type'],v['resid'],v['residue']] and
                        float(t[6])==float(v['charge_e']), 'Protein ITP mismatch at '+str(ix))
            require(t[0]==str(j) and v['system_row']==str(ix) and v['atom']==t[4] and
                    0<float(t[7])<100 and (float(t[7])<2)==(v['element']=='H'), 'Atom order/mass mismatch')
            rows.append(dict(system_row=str(ix),dump_index=str(ix-1),molecule_type=molecule,
                chain=chain,resid=t[2],residue=t[3],atom=t[4],element=v['element'],local_row=t[0],
                parent_system=parent,pdb_serial=v.get('pdb_serial',''),reference_row=v.get('reference_row',''),
                atom_type=t[1],mass_Da=t[7],charge_e=t[6]))
        edges.extend((int(v[0])+offset-1,int(v[1])+offset-1) for v in top['bonds'])
    adj = [set() for _ in range(N)]
    for i,j in edges:
        require(0<=i<N and 0<=j<N and i!=j and j not in adj[i] and rows[i]['chain']==rows[j]['chain'],
                'Invalid covalent connectivity')
        adj[i].add(j)
        adj[j].add(i)
    h = np.array([i for i,r in enumerate(rows) if r['element']=='H'])
    par = np.array([int(rows[i]['parent_system'])-1 for i in h])
    require(len(h)==3812 and len(edges)==7679 and all(adj[i]=={j} for i,j in zip(h,par))
            and all(adj[P+a.GetIdx()]=={P+b.GetIdx() for b in a.GetNeighbors()} for a in mol.GetAtoms()),
            'Covalent graph or hydrogen parent changed')
    ch2 = [int(v['reference_row']) for v in lig[27:29]]
    q = np.array([float(v['resp2_e']) for v in lig])
    require(abs(q.sum())<1.e-5 and q[27]!=q[28] and ch2==([28,29] if name=='R-Pyd' else [29,28]) and
            sorted(int(v['reference_row']) for v in lig)==list(range(1,43)) and
            all(v['parent_row']=='9' for v in lig[27:29]), 'C9 mapping or charges changed')
    baseline = np.array([i for i,r in enumerate(rows) if r['chain']+':'+r['resid'] in POCKET
                         and r['atom'] in ('N','CA','C')])
    g,pocket = groups.selections(rows,baseline,None)
    g['Protein_Heavy'] = np.array([i for i,r in enumerate(rows[:P]) if r['element']!='H'])
    for ch in 'BCD':
        g['CA_'+ch] = np.intersect1d(g['C_alpha'],g['Chain_'+ch])
    g['Pocket_CA'] = np.intersect1d(g['C_alpha'],g['Pocket'])
    dock = np.array([[float(r[k+'_A']) for k in 'xyz'] for r in rec+lig])
    validate_xyz(mol,dock[P:])
    require(np.max(abs(mol.GetConformer().GetPositions()-dock[P:]))<.00006,'Docked pose changed')
    lines = (d/'complex.gro').read_text('ascii').splitlines()[2:-1]
    x0 = coords(lines,8)*10
    require(len(lines)==N and all(r['atom']==s[10:15].strip() and r['residue']==s[5:10].strip() and
            int(s[15:20])==i for i,(r,s) in enumerate(zip(rows,lines),1)) and
            np.max(np.ptp(x0-dock,axis=0))<.0001, 'Initial pose or complex order changed')
    sign = int(np.sign(pbc.signed(dock,np.array([sorted(adj[P+8])]))[0]))
    c = SimpleNamespace(name=name,rows=rows,lig=lig,groups=g,ref=x0,dock=dock,target=x0,
        status=dict(pocket=pocket,recovery=None,synthetic_analysis=preview),
        mass=np.array([float(r['mass_Da']) for r in rows]),mol=mol,edges=np.asarray(edges),
        adj=adj,h=h,par=par,weight=None,stored=(),
        identity=dict(cip=labels(mol),c9_sign=sign,H28_H29_reference=ch2),
        clock=dict(initial_step=first,target_step=first+5000*(count-1),
                   intervals_steps={'nstxout-compressed':5000},frames=count,dt_ps=.002))
    c.tracker = pbc.Tracker(c)
    c.tracker.validate(x0)
    return c


def bind_constraints(c,folder,dump):
    """Use TPR constraint targets on the trajectory, not PDB template X-H lengths."""
    import amber_live_energy as amber
    from gmx292 import sorted_pair
    from hashlib import sha256
    ref=amber.tpr(amber.normalize((folder/'expanded.top').read_text('utf8')),dump)
    require(ref.parents==dict(zip(c.h,c.par)) and
            all(a['name']==r['atom'] and a['chain']==r['chain'] and a['resnum']==int(r['resid'])
                for a,r in zip(ref.atoms,c.rows)), 'Inconsistent TPR atom/parent mapping')
    lengths=[]
    for h,p in zip(c.h,c.par):
        terms=ref.terms['BOND',sorted_pair(int(h),int(p))]
        require(len(terms)==1 and terms[0][1] is None and .075<terms[0][0]<.15,
                'Expected an explicit X-H constraint at hydrogen '+str(h+1))
        lengths.append(10.*terms[0][0])
    c.tracker.h0=np.asarray(lengths)
    # 0.001 nm XTC rounding can affect both endpoints in three dimensions.
    c.tracker.h_tolerance=.025
    c.identity['constraints']=dict(count=len(lengths),tolerance_A=.025,
        targets_sha256=sha256(np.array(lengths,dtype='<f8').tobytes()).hexdigest())
    return c


def stream_raw(xtc):
    from mdtraj.formats import XTCTrajectoryFile
    with XTCTrajectoryFile(str(xtc),'r') as f:
        while True:
            xyz,t,step,cell = f.read(n_frames=100)
            if not len(xyz):
                break
            require(len(t)==len(xyz)==len(step)==len(cell), 'Missing XTC metadata')
            for x,ps,k,b in zip(xyz,t,step,cell):
                yield int(k),float(ps),x.astype(float)*10,b.astype(float)*10


def cache(c, raw, out, origin):
    out.mkdir(parents=True)
    length = c.clock['frames']
    x = np.lib.format.open_memmap(out/'continuous_A.npy',mode='w+',dtype=np.float32,shape=(length,N,3))
    cells = np.empty((length,3,3))
    qc = []
    first = c.clock['initial_step']
    tr = c.tracker
    tr.last = first-5000  # this trajectory includes production time zero
    for j,(step,t,v,b) in enumerate(raw):
        require(j<length and step==first+j*5000 and abs(t-step*.002)<.01,'Off-clock frame '+str(j))
        whole,lifts,stat = tr.step(tr.order,v,b,step,2)
        x[j] = whole
        cells[j] = b
        if j==0:
            # Keep the original reference geometry for label/handedness checks only.
            c.ref = c.target = x[0].astype(float)
        qc.append(dict(row=j+1,step=step,relative_ps=j*10.,part=1,absolute_ps=t,**stat))
    require(len(qc)==length and length>1,'Incomplete solute trajectory')
    x.flush()
    del x
    table(out/'pbc.csv',qc)
    table(out/'solute.csv',c.rows)
    table(out/'atom-map.csv',c.lig)
    np.save(out/'boxes_A.npy',cells)
    save(out/'cache.json',dict(name=c.name,source=origin,clock=c.clock,identity=c.identity,
         synthetic=c.status['synthetic_analysis'],pocket=c.status['pocket'],
         files={f.name:run.digest(f) for f in out.iterdir()}))


def reopen(c, folder, origin):
    doc = read(folder/'cache.json')
    require(doc['source']==origin and doc['name']==c.name and doc['identity']==c.identity and
            doc['clock']==c.clock and doc['synthetic']==c.status['synthetic_analysis'] and
            set(doc['files'])=={'continuous_A.npy','boxes_A.npy','pbc.csv','solute.csv','atom-map.csv'}
            and all(run.digest(folder/k)==h for k,h in doc['files'].items()), 'Mismatched trajectory cache')
    xyz = np.load(folder/'continuous_A.npy',mmap_mode='r',allow_pickle=False)
    require(xyz.shape==(c.clock['frames'],N,3), 'Wrong trajectory cache shape')
    c.ref = c.target = xyz[0].astype(float)
    c.tracker.validate(c.ref)

    def frames():
        for j,x in enumerate(xyz):
            yield dict(row=j+1,step=c.clock['initial_step']+j*5000,relative_ps=j*10.,part=1),x.astype(float)
    return frames


def import_run(md,raw,dest,name):
    first,count = proof(md,raw,name)
    folder = raw/name
    c = context(folder,name,first,count)
    import gzip
    with gzip.open(folder/'production-topology.txt.gz','rt',encoding='utf8',errors='replace') as f:
        bind_constraints(c,folder,f.read())
    origin = sha(folder/'handoff.json')
    if not dest.exists():
        cache(c,stream_raw(folder/'solute.xtc'),dest,origin)
    return c,reopen(c,dest,origin)


def check_pair(a,b):
    require((a.name,b.name)==assets.MEMBERS and a.clock==b.clock and a.rows[:P]==b.rows[:P]
            and a.status==b.status,'Not a comparable R/S pair')
    for r in b.lig:
        v = a.lig[int(r['reference_row'])-1]
        require(r['element']==v['element'] and r['reference_parent']==v['parent_row'] and
                (not r['parent_row'] or b.lig[int(r['parent_row'])-1]['reference_row']==v['parent_row'])
                and all(r.get(k)==v.get(k) for k in ('resp2_e','gas_e','water_e')), 'Broken mirrored charge map')

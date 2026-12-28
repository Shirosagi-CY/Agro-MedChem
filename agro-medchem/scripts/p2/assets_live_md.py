"""Project-specific 3ABV/Pyd identity and provenance checks. No simulation."""
from shutil import copyfile
import numpy as np
from scipy.spatial import cKDTree
from rdkit import Chem
import ligands  # load shared P1 libraries
import jobs
import resp_source
from mw import read, save, sha, table, require
from poses import load_poses, csvrows, local_sites, crosswalk
from stereo_map import labels

MEMBERS = ('R-Pyd', 'S-Pyd')
CHAINS = 'BCD'
NPROT, NLIG = 7548, 42
N = NPROT + NLIG
FF = ('ffbonded.itp','ffnonbonded.itp','ions.itp','spce.itp')
# Pin the exact project structures from which reuse of chemistry is allowed.
P245 = 'dc0e6378d59f421c0fd3aef0acaccc8152d9ccaf4737c88fe33f5dd9da342d00'
P222 = 'ce73c6d3061fb4567529e37ab6cd35d0f18382939b91e03f5a08e9f2ba03b1fb'
PROT = ['receptor/'+n for n in ['chains.csv','histidines.csv','cysteines.csv','residues.csv',
        'forcefield.json','protein-map.csv']+['chain_'+c+'.itp' for c in CHAINS]]
LIG = ['sites.csv','order-sensitivity.csv','improper-centers.csv'] + [
    n+'/'+k for n in MEMBERS for k in ('ligand.itp','ligand_types.itp','conversion.json')]


def check(doc,root,files):
    for k in files:
        f = root/k
        require(not f.is_symlink() and sha(f)==doc['files'][k], 'Changed source '+str(f))


def evidence(dry,draft,ff):
    require(sha(dry/'manifest.json')==P245 and sha(draft/'manifest.json')==P222,
            'Only the audited P2.4.5 receptor and P2.2.2 parameter library may be used')
    a,b=read(dry/'manifest.json'),read(draft/'manifest.json')
    require(a['inputs']['draft_sha256']==P222 and a['geometry_thresholds']=='PASS'
            and not a['simulation_ready'] and b['profile']=='GAFF 2.2.30' and b['policy']=='aromatic'
            and b['charges']=='WAITING_RESP2' and not b['simulation_ready'],'Unexpected upstream state')
    check(a,dry,PROT)
    check(b,draft,LIG)
    check(read(dry/'receptor/forcefield.json'),ff,FF)


def pack(a):
    evidence(a.dry,a.draft,a.ff)
    a.out.mkdir(parents=True)
    for src,files in [(a.dry,PROT+['manifest.json']),(a.draft,LIG+['manifest.json']),(a.ff,FF)]:
        root=a.out/('protein' if src==a.dry else 'gaff' if src==a.draft else 'ff')
        for k in files:
            (root/k).parent.mkdir(parents=True,exist_ok=True)
            copyfile(src/k,root/k)
    return library(a.out)['summary']


def sections(path):
    d={}
    for line in path.read_text('utf-8-sig').splitlines():
        s=line.split(';',1)[0].strip()
        if not s or s.startswith('#'):
            continue
        if s.startswith('['):
            key=s.strip('[] ').lower()
            d.setdefault(key,[])
        else:
            d[key].append(s.split())
    return d


def library(root):
    p,b,ff=root/'protein',root/'gaff',root/'ff'
    evidence(p,b,ff)
    pr=p/'receptor'
    atoms=csvrows(pr/'protein-map.csv')
    require(len(atoms)==NPROT and all(int(r['system_row'])==j for j,r in enumerate(atoms,1))
            and abs(sum(float(r['charge_e']) for r in atoms)-9)<1.e-6, 'Protein atom/electric charge mismatch')
    chains={}
    for c in CHAINS:
        rows=[r for r in atoms if r['chain']==c]
        s=sections(pr/('chain_'+c+'.itp'))
        require(len(rows)==len(s['atoms']) and s['moleculetype']==[['Protein_chain_'+c,'3']]
                and all((t[0],t[1],t[2],t[3],t[4])==(r['chain_row'],r['atom_type'],r['resid'],r['residue'],r['atom'])
                and float(t[6])==float(r['charge_e']) for r,t in zip(rows,s['atoms'])), 'Chain map mismatch '+c)
        chains[c]=s
    d=sections(b/MEMBERS[0]/'ligand.itp')
    t=sections(b/MEMBERS[0]/'ligand_types.itp')
    require(d==sections(b/MEMBERS[1]/'ligand.itp') and t==sections(b/MEMBERS[1]/'ligand_types.itp')
            and len(d['atoms'])==NLIG and len(d['pairs'])==87 and len(t['atomtypes'])==17
            and all(row[6]=='AGRO_PENDING' for row in d['atoms']), 'Mismatched Pyd library')
    impr=[row for row in d['dihedrals'] if row[4]=='4']
    require(len(impr)==11 and ['24','6','7','4','4','180','4.6024','2'] in impr
            and all(row[2]!='8' for row in impr),'Changed N7/N8 decision')
    hist=csvrows(pr/'histidines.csv')
    cys=csvrows(pr/'cysteines.csv')
    summary=dict(repair=P245,parameters=P222,protein='amber99sb-ildn',water='SPC/E',
        ligand='GAFF 2.2.30',improper=impr,ligand_pairs=len(d['pairs']),lj14=0.5,coulomb14=5/6,
        chains=csvrows(pr/'chains.csv'),histidines={r['site']:r['selected'] for r in hist},
        cysteines={r['site']:r['selected'] for r in cys},model='3ABV simplified B, no membrane, metals or cofactors')
    return dict(atoms=atoms,xyz=np.array([[r[k+'_A'] for k in 'xyz'] for r in atoms],float),
                chains=chains,protein=pr,gaff=b,ff=ff,ligand=d,types=t,summary=summary)


def heights(xyz):
    result={}
    for center,adj in ((7,[24,6,4]),(8,[3,13,20])):
        a,b,c=xyz[np.array(adj)-1]
        normal=np.cross(b-a,c-a)
        result['N'+str(center)]=abs(float((xyz[center-1]-a)@normal/np.linalg.norm(normal)))
    return result


def contacts(lib,p):
    """Report nearest contacts by element class and reject severe interpenetration."""
    h=np.array([r['element']=='H' for r in lib['atoms']])
    y=p['xyz']
    l=np.array([r['element']=='H' for r in p['rows']])
    result=[]
    for a,b in [(0,0),(0,1),(1,0),(1,1)]:
        ia=np.flatnonzero(h==a)
        ib=np.flatnonzero(l==b)
        d,nearest=cKDTree(lib['xyz'][ia]).query(y[ib])
        k=int(d.argmin())
        j=int(ia[nearest[k]])
        i=int(ib[k])
        r=lib['atoms'][j]
        floor=(1.8,1.15,.85)[a+b]
        result.append(dict(protein=f"{r['chain']}:{r['resid']}:{r['atom']}",system_row=j+1,
            ligand=p['names'][i],minimum_A=float(d[k]),floor_A=floor,pass_minimum=bool(d[k]>=floor)))
    return result


def identity(lib,p):
    name=p['molecule']
    d=lib['ligand']
    require(p['names']==[row[4] for row in d['atoms']] and p['charge']==0
            and p['mirror']==(name==MEMBERS[1]) and {str(k):v for k,v in labels(p['mol']).items()}=={'13':name[0]},
            'Wrong ordered atoms, formal charge or CIP for '+name)
    for key in ('bonds','pairs'):
        require({tuple(sorted(map(int,row[:2]))) for row in d[key]}==p['graph'][key],'Wrong '+key+' for '+name)
    src=read(lib['gaff']/name/'conversion.json')['bond_orders']
    mol=Chem.Mol(p['mol'])
    Chem.Kekulize(mol,clearAromaticFlags=True)
    orders={tuple(sorted((b.GetBeginAtomIdx()+1,b.GetEndAtomIdx()+1))):int(b.GetBondTypeAsDouble())
            for b in mol.GetBonds()}
    require(orders=={(i,j):o for i,j,o in src},'Changed bond orders for '+name)
    require({r['reference_row'] for r in p['rows'] if r['member_row'] in (28,29) and r['parent_row']==9}
            =={28,29},'Wrong C9 methylene hydrogen mapping')
    return dict(contacts=contacts(lib,p),height_A=heights(p['xyz']),pose_id=p['pose_id'],
                sha256=sha(p['source']/'pose.sdf'),cip={'13':name[0]})


def inspect(lib,folder):
    poses,report=load_poses(folder)
    require(tuple(poses)==MEMBERS and report['reference']==MEMBERS[0],'Require confirmed R-Pyd / S-Pyd poses')
    crosswalk(poses,MEMBERS[0])
    audit={}
    for n,p in poses.items():
        require(read(p['source']/'pose.json')['engine']=='vina','A fresh Vina pose is required for '+n)
        item=identity(lib,p)
        item['tetrahedra']=local_sites(poses[MEMBERS[0]],p)
        item['CH2']={r['atom']:r['reference_row'] for r in p['rows'] if r['member_row'] in (28,29)}
        audit[n]=item
    return poses,dict(library=lib['summary'],job_sha256=report['job_sha256'],members=audit)


def writeback(p,values,ref):
    result=[]
    for i,r in enumerate(p['rows'],1):
        v=values[i]
        require(all(str(r[key])==v[key] for key in ('member_row','reference_row','element','parent_row'))
                and resp_source.D(v['resp2_e'])==ref[r['reference_row']], 'Incorrect charge map at '+r['atom'])
        row=dict(r,system_row=NPROT+i)
        row.update({k:v[k] for k in ('gas_file_row','water_file_row','gas_e','water_e','resp2_e')})
        result.append(row)
    return result


def charges(poses,jobdir,analysis):
    job,mols,rows,report=jobs.preflight(jobdir)
    payload,ref,provenance=resp_source.delivery(analysis,job,mols,rows,report)
    require(set(payload)==set(MEMBERS) and len(ref)==NLIG and ref[28]!=ref[29]
            and all([28,29] in phase['released_CH2'] for phase in provenance['phases'].values()),
            'Both Pyd ligands and distinct C9 hydrogen charges are required')
    mapped={n:writeback(p,payload[n],ref) for n,p in poses.items()}
    return mapped,provenance

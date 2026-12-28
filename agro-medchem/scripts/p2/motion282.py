"""Fixed atom identities, independent internal and receptor-frame metrics for P2.8.2."""
from pathlib import Path
from types import SimpleNamespace
from collections import defaultdict
import numpy as np
from rdkit import Chem,RDConfig
from rdkit.Chem import ChemicalFeatures
import prep281 as p
from mw import read,require,sha
from poses import csvrows
from stereo_map import labels,stereo

P=p.g.P
N=p.g.N
CHAIN='BCD'
KEYS=('B:173','C:46','D:91')
FIT=dict(p.g.FITS,heavy='Protein_Heavy')
# Each entry specifies alignment first, then measurement. Internal comparisons use two independent fits.
PAIRS=dict(protein=('protein','Backbone'),ligand_internal=('ligand','LIG_Heavy'),
    ligand_pose=('pocket','LIG_Heavy'),ligand_global=('protein','LIG_Heavy'),
    ligand_dock=('docking','LIG_Heavy'),ligand_pose_all=('pocket','LIG'),
    ca_global=('protein','C_alpha'),ca_self=('ca','C_alpha'),
    protein_heavy=('heavy','Protein_Heavy'),pocket_global=('protein','Pocket_Backbone'),
    pocket_local=('pocket','Pocket_Backbone'),pocket_heavy=('pocket','Pocket_Heavy'))
for chain in CHAIN:
    PAIRS['chain_'+chain+'_global']=('protein','Backbone_'+chain)
    PAIRS['chain_'+chain+'_local']=('chain-'+chain,'Backbone_'+chain)
RG=('Protein','Chain_B','Chain_C','Chain_D','Protein_LIG','LIG')
MATCHES=(('protein','ligand_internal'),('protein_heavy','ligand_internal'),('ca_self','ligand_internal'),
         ('protein','ligand_global'),('pocket_local','ligand_pose'))


def site(row):
    return row['chain']+':'+row['resid']


def setup(folder,doc,n):
    q=doc['members'][n]
    rows=csvrows(folder/'solute.csv')
    lig=csvrows(folder/'atoms.csv')
    refs=csvrows(folder/'original-atoms.csv')
    groups={k:np.array(v,int)-1 for k,v in read(folder/'groups.json').items()}
    groups['Protein_Heavy']=np.array([i for i,r in enumerate(rows[:P]) if r['element']!='H'])
    for ch in CHAIN:
        groups['CA_'+ch]=np.array([i for i in groups['C_alpha'] if rows[i]['chain']==ch])
    groups['Pocket_CA']=np.intersect1d(groups['C_alpha'],groups['Pocket'])
    with np.load(folder/'references.npz',allow_pickle=False) as f:
        start,ref,dock,mass=[f[k] for k in ('production_A','reference_A','docking_A','mass_Da')]
    require(all(x.shape==(N,3) and np.isfinite(x).all() for x in (start,ref,dock)) and np.all(mass>0)
        and np.array_equal(mass,[float(r['mass_Da']) for r in rows]),'Invalid reference or topology masses')
    mol=stereo(Chem.MolFromMolBlock((folder/'original-pose.sdf').read_text('utf8').split('$$$$')[0],removeHs=False))
    require(len(refs)==len(lig)==42 and labels(mol)=={'13':n[0]} and
            q['identity']['cip']==labels(mol) and np.max(abs(dock[P:]-mol.GetConformer().GetPositions()))<6e-5 and
            all(all(r[k]==v[k] for k in ('member_row','reference_row','molecule','parent_row','element'))
                for r,v in zip(refs,lig)),'Ligand identity, starting geometry or reference rows changed')
    p.audit.validate_map(lig,n,dict(q,reference_H28_H29=q['identity']['H28_H29_reference']))
    adj=[set() for _ in rows]
    bonds=csvrows(folder/'bonds.csv')
    edges=np.array([[int(u['first'])-1,int(u['second'])-1] for u in bonds])
    for (i,j),r in zip(edges,bonds):
        require(0<=i<N and 0<=j<N and i!=j and j not in adj[i] and rows[i]['chain']==rows[j]['chain']
                and (r['kind']=='CONSTR')==('H' in (rows[i]['element'],rows[j]['element'])),'Bond map changed')
        adj[i].add(j)
        adj[j].add(i)
    h=np.array([i for i,r in enumerate(rows) if r['element']=='H'])
    par=np.array([int(rows[i]['parent_system'])-1 for i in h])
    require(len(edges)==7679 and len(h)==3812 and all(adj[i]=={j} and rows[j]['element']!='H' for i,j in zip(h,par))
        and all(adj[i+P]=={j.GetIdx()+P for j in atom.GetNeighbors()} for i,atom in enumerate(mol.GetAtoms())),
        'Hydrogen parent or ligand graph changed')
    c=SimpleNamespace(name=n,status=q,identity=q['identity'],clock=doc['clock'],rows=rows,lig=lig,ref=start,
        target=ref,dock=dock,mass=mass,groups=groups,mol=mol,edges=edges,adj=adj,h=h,par=par,
        weight=mass if doc['mass_weighted'] else None,stored=doc['fits'])
    c.tracker=p.b.Tracker(c)
    c.tracker.validate(start)
    return c


def choices(c,custom):
    pairs=dict(PAIRS)
    for request in custom:
        key,sep,group=request.partition('/')
        require(sep and key in FIT and group in c.groups,'Expected FIT/GROUP from the fixed groups')
        label=key+'__'+group
        require(label not in pairs,'Duplicate selection')
        pairs[label]=(key,group)
    return pairs


def rms(d,w=None):
    d2=np.einsum('ij,ij->i',d,d)
    return float(np.sqrt(d2.mean() if w is None else d2@w/w.sum()))


def gyrate(x,m):
    center=m@x/m.sum()
    return rms(x-center,m)


class Fluctuation:
    """Per-atom Euclidean RMS fluctuation about its time mean. No temporal Bessel correction."""
    def __init__(self,ids):
        self.ids=ids
        self.n=0
        self.mean=np.zeros((len(ids),3))
        self.m2=np.zeros(len(ids))

    def add(self,y):
        self.n+=1
        d=y-self.mean
        self.mean+=d/self.n
        self.m2+=np.einsum('ij,ij->i',d,y-self.mean)

    def values(self):
        require(self.n>=2,'RMSF needs at least two frames')
        return np.sqrt(np.maximum(self.m2,0.)/self.n)


class Hydrogen:
    """Direct Pyd contacts. Count unique D/A pairs, retain D-H-A detail with original IDs."""
    def __init__(self,c,distance,angle):
        f=ChemicalFeatures.BuildFeatureFactory(str(Path(RDConfig.RDDataDir)/'BaseFeatures.fdef'))
        groups=f.GetFeaturesForMol(c.mol)
        acceptors=sorted({i for g in groups if g.GetFamily()=='Acceptor' for i in g.GetAtomIds()})
        require(acceptors==[3,15,19] and not any(g.GetFamily()=='Donor' for g in groups),
                'Unexpected Pyd donor or acceptor assignment')
        self.a=np.array(acceptors)+P
        self.h,self.d=np.array([(i,j) for i,j in zip(c.h,c.par) if i<P and c.rows[j]['element'] in ('O','N')]).T
        self.c=c
        self.distance=distance
        self.angle=angle
        self.events=[]
        self.counts=defaultdict(int)
        self.byres=defaultdict(int)
        self.nearest={}
        heavy=c.groups['LIG_Heavy']
        for k in KEYS:
            ids=[i for i in range(P) if site(c.rows[i])==k and c.rows[i]['element']!='H']
            self.nearest[k]=(np.array(ids),heavy)
        self.names={site(c.rows[i]):c.rows[i]['residue'] for i in c.groups['C_alpha']}
        self.pocket=set(c.status['pocket'])

    def observe(self,x,ix):
        pairs=set()
        residues=set()
        d=x[self.d,None]-x[self.a]
        d2=np.einsum('ijk,ijk->ij',d,d)
        ii,jj=np.where(d2<=self.distance**2)
        for j,k in zip(ii,jj):
            a,h,donor=int(self.a[k]),int(self.h[j]),int(self.d[j])
            u=x[donor]-x[h]
            v=x[a]-x[h]
            scale=np.linalg.norm(u)*np.linalg.norm(v)
            require(scale>1e-8,'H-bond angle undefined')
            angle=float(np.rad2deg(np.arccos(np.clip(u@v/scale,-1,1))))
            if angle<self.angle:
                continue
            r=self.c.rows[donor]
            key=site(r)
            pairs.add((donor,a))
            residues.add(key)
            self.events.append(dict(step=ix['step'],relative_ps=ix['relative_ps'],site=key,residue=r['residue'],
                donor=r['atom'],hydrogen=self.c.rows[h]['atom'],acceptor=self.c.rows[a]['atom'],
                donor_row=donor+1,H_row=h+1,acceptor_row=a+1,member_row=a-P+1,
                R_reference=self.c.lig[a-P]['reference_row'],DA_A=float(np.sqrt(d2[j,k])),DHA_deg=angle))
        for key in pairs:
            self.counts[key]+=1
        for key in residues:
            self.byres[key]+=1
        result=dict(nHbond=len(pairs),nHbond_pocket=sum(site(self.c.rows[i]) in self.pocket for i,_ in pairs))
        for key,(grp,heavy) in self.nearest.items():
            label=key.replace(':','')
            dx=x[grp,None]-x[heavy]
            result[label+'_nearest_A']=float(np.sqrt(np.einsum('ijk,ijk->ij',dx,dx).min()))
            result[label+'_Hbond']=int(key in residues)
            result[label+'_O16']=int(any(site(self.c.rows[i])==key and a==P+15 for i,a in pairs))
        return result

    def occupancy(self,n):
        sites=[]
        for key,r in self.names.items():
            if key in self.pocket or key in self.byres or key in KEYS:
                sites.append(dict(site=key,residue=r,pocket=int(key in self.pocket),frames=self.byres[key],
                                  valid=n,occupancy_pct=100*self.byres[key]/n))
        pairs=[dict(site=site(self.c.rows[i]),residue=self.c.rows[i]['residue'],donor=self.c.rows[i]['atom'],
                donor_row=i+1,acceptor=self.c.rows[a]['atom'],acceptor_row=a+1,frames=cnt,valid=n,
                occupancy_pct=100*cnt/n) for (i,a),cnt in sorted(self.counts.items())]
        return sites,pairs


class Metrics:
    def __init__(self,c,extra,mass,distance,angle):
        self.c=c
        self.pairs=choices(c,extra)
        self.hb=Hydrogen(c,distance,angle)
        self.weights={k:c.mass[v] if mass else None for k,v in c.groups.items()}
        fs=[('protein','C_alpha'),('pocket','Pocket_CA'),('pocket','Pocket_Heavy'),
            ('protein','LIG'),('pocket','LIG'),('ligand','LIG')]
        fs+=[('chain-'+k,'CA_'+k) for k in CHAIN]
        self.fluct={v:Fluctuation(c.groups[v[1]]) for v in fs+list(self.pairs.values())}
        self.blocks={}
        for align,grp in self.fluct:
            self.blocks.setdefault(align,[]).append(grp)
        self.slices={}
        for key in RG:
            ids=c.groups[key]
            require(len(ids)>0 and np.all(np.diff(ids)==1),'Noncontiguous Rg group')
            self.slices[key]=slice(ids[0],ids[-1]+1)

    def add(self,ix,x,m):
        c=self.c
        require(x.shape==(N,3) and np.isfinite(x).all(),'Wrong solute coordinates')
        c.tracker.validate(x)
        matrices=dict(zip(c.stored,m))
        values={}
        for key,groups in self.blocks.items():
            target=c.dock if key=='docking' else c.target
            ids=c.groups[FIT[key]]
            calc=p.b.fit(x,target,ids,c.weight)
            if key in matrices:
                require(np.max(abs(matrices[key]-calc))<1e-8,'Incorrect saved fit '+key)
            y=p.b.transform(x,calc)
            for group in groups:
                f=self.fluct[key,group]
                z=y[f.ids]
                f.add(z)
                values[key,group]=rms(z-target[f.ids],self.weights[group])
                if (key,group)==('pocket','LIG'):
                    w=c.mass[f.ids]
                    com=float(np.linalg.norm(w@(z-target[f.ids])/w.sum()))
        row={label+'_A':values[pair] for label,pair in self.pairs.items()}
        row['ligand_COM_A']=com
        diff=x[c.groups['Pocket_Heavy'],None]-x[c.groups['LIG_Heavy']]
        row['pocket_nearest_A']=float(np.sqrt(np.einsum('ijk,ijk->ij',diff,diff).min()))
        for k,s in self.slices.items():
            row['Rg_'+k+'_A']=gyrate(x[s],c.mass[s])
        row.update(self.hb.observe(x,ix))
        return dict(ix,**row)

    def details(self):
        c=self.c
        rows=[]
        for (align,group),f in self.fluct.items():
            for i,v in zip(f.ids,f.values()):
                z=c.rows[i]
                rows.append(dict(fit=align,group=group,chain=z['chain'],resid=z['resid'],residue=z['residue'],
                    atom=z['atom'],element=z['element'],system_row=i+1,dump_index=i,
                    member_row=z['local_row'] if i>=P else '',reference_row=z['reference_row'],
                    parent_system=z['parent_system'],in_pocket=int(site(z) in c.status['pocket']),
                    frames=f.n,RMSF_A=float(v)))
        return rows

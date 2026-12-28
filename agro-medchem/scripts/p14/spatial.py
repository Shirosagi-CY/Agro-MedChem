"""Receptor-frame comparisons. Protein IDs refer to P1.3. Ligand IDs refer to P0."""
import csv
import math
import numpy as np
from rdkit import Chem
from scipy.spatial.distance import cdist
from pdbqt import require

ACCEPTORS={'OA','NA','SA'}
PT=Chem.GetPeriodicTable()


def permutations(mol):
    m=Chem.RemoveHs(mol)
    maps=m.GetSubstructMatches(m,uniquify=False,useChirality=True,maxMatches=4097)
    require(0<len(maps)<=4096,'Review heavy atom symmetries before clustering')
    return np.array(maps)


def rmsd(a,b,maps):
    delta=a-b[maps]
    return float(np.sqrt(np.min(np.mean(np.sum(delta*delta,axis=2),axis=1))))


def triplet(d,h,a,opts):
    da,ha,dh=[float(np.linalg.norm(p-q)) for p,q in [(d,a),(h,a),(d,h)]]
    if da>opts['donor_acceptor_A'] or ha>opts['hydrogen_acceptor_A'] or min(dh,ha)<1e-6:
        return None
    angle=math.degrees(math.acos(np.clip(np.dot(d-h,a-h)/(dh*ha),-1,1)))
    if angle>=opts['min_DHA_deg']:
        return dict(DA_A=da,HA_A=ha,DHA_deg=angle)


class Pocket:
    def __init__(self,folder):
        with (folder/'atom_map.csv').open(encoding='utf-8-sig',newline='') as f:
            r=self.rows=list(csv.DictReader(f))
        self.xyz=np.array([[a[k+'_A'] for k in 'xyz'] for a in r],float)
        self.key=[(a['chain'] or '_')+':'+a['resseq_icode'] for a in r]
        self.names=dict(zip(self.key,[a['residue'] for a in r]))
        self.heavy=np.array([i for i,a in enumerate(r) if a['original_serial']],int)
        self.hyd=np.array([i for i,a in enumerate(r) if a['parent_original_serial']],int)
        lookup={r[i]['original_serial']:i for i in self.heavy}
        self.donors={h:lookup[r[h]['parent_original_serial']] for h in self.hyd if r[h]['ad_type']=='HD'}
        self.acceptors=[i for i in self.heavy if r[i]['ad_type'] in ACCEPTORS]
        self.radii=np.array([PT.GetRvdw('C' if r[i]['ad_type']=='A' else r[i]['ad_type'][0]) for i in self.heavy])
        ids={s:i for i,s in enumerate(self.names)}
        self.residx=np.array([ids[self.key[i]] for i in self.heavy])
        require(len(self.heavy)==len(lookup) and np.isfinite(self.xyz).all(),'Invalid protein map')

    def bonds(self,atoms,xyz,dist,o):
        result={}
        def check(direction,i,j,h):
            # i is always a ligand heavy atom, j a receptor heavy atom.
            if dist[i,j]>o['donor_acceptor_A']:
                return
            rec=direction=='protein'
            geom=triplet(self.xyz[j],self.xyz[h],xyz[i],o) if rec else triplet(xyz[i],xyz[h],self.xyz[j],o)
            if not geom:
                return
            key=(i,j,direction)
            if key in result and result[key]['HA_A']<=geom['HA_A']:
                return
            b=self.rows[j]
            result[key]=dict(residue=self.key[j],name=b['residue'],donor=direction,
                protein_atom=b['atom'],protein_serial=b['pdbqt_serial'],ligand_row=int(i+1),
                ligand_atom=atoms[i]['pdbqt_name'],H_id=self.rows[h]['pdbqt_serial'] if rec else h+1,**geom)
        for i,a in enumerate(atoms):
            if a['ad_type'] in ACCEPTORS:
                for h,j in self.donors.items():
                    check('protein',i,j,h)
            if a['ad_type']=='HD':
                for j in self.acceptors:
                    check('ligand',int(a['parent_row'])-1,j,i)
        return list(result.values())

    def evaluate(self,mol,bundle,box,engine,o):
        atoms=bundle['atoms']
        xyz=mol.GetConformer().GetPositions()
        ix=np.array([i for i,a in enumerate(atoms) if a['element']!='H'],int)
        hi=np.array([i for i,a in enumerate(atoms) if a['element']=='H'],int)
        dist=cdist(xyz,self.xyz)
        hh=dist[np.ix_(ix,self.heavy)]
        best=hh.min(axis=0)
        minima=np.full(len(self.names),np.inf)
        np.minimum.at(minima,self.residx,best)
        contacts={}
        for n in np.flatnonzero(best<=o['contact_A']):
            j=self.heavy[n]
            key=self.key[j]
            if key in contacts and contacts[key]['distance_A']<=best[n]:
                continue
            i=ix[hh[:,n].argmin()]
            b=self.rows[j]
            contacts[key]=dict(residue=key,name=b['residue'],protein_atom=b['atom'],
                protein_serial=b['pdbqt_serial'],ligand_row=int(i+1),distance_A=float(best[n]))
        clashes=[]
        def overlaps(left,right,limits,kind):
            sub=dist[np.ix_(left,right)]
            for a,b in zip(*np.where(sub<limits)):
                clashes.append(dict(kind=kind,ligand_row=int(left[a]+1),residue=self.key[right[b]],
                        protein_serial=self.rows[right[b]]['pdbqt_serial'],distance_A=float(sub[a,b])))
        radii=np.array([PT.GetRvdw(atoms[i]['element']) for i in ix])
        overlaps(ix,self.heavy,o['heavy_clash_ratio']*(radii[:,None]+self.radii[None,:]),'heavy-heavy')
        overlaps(hi,self.heavy,1.2,'H-heavy')
        overlaps(hi,self.hyd,1.0,'H-H')
        overlaps(ix,self.hyd,1.2,'heavy-H')
        offset=xyz[ix]-np.array(box['center_A'])
        margin=np.array(box[engine+'_size_A'])/2-np.abs(offset)
        a,b=np.unravel_index(margin.argmin(),margin.shape)
        edge=float(margin[a,b])
        flags=(['outside'] if edge<0 else [])+(['clash'] if clashes else [])
        return dict(status='REVIEW' if flags else 'PASS',reason=','.join(flags),clashes=clashes,
            edge_A=edge,axis='xyz'[b]+('+' if offset[a,b]>0 else '-'),edge_row=int(ix[a]+1),
            boundary=edge<o['boundary_warning_A'],hbonds=self.bonds(atoms,xyz,dist,o),
            contacts=list(contacts.values()),distances=minima.tolist()),xyz[ix]

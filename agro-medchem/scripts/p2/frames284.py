"""P2.8.4 fixed reference, row identity, and original-frame extraction."""
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from rdkit import Chem
import prep281 as p,motion282 as mo,export281
from mw import require,read,save,sha,table
from poses import csvrows
from stereo_map import stereo,labels

NAMES=p.audit.NAMES
TIME=('row','step','relative_ps','time_ps','part')
FIT={'backbone':'Backbone','ca':'C_alpha','pocket':'Pocket_Backbone'}
DATA=('atoms.csv','solute.csv','original-atoms.csv','original-pose.sdf','bonds.csv','groups.json')


def prepare(args):
    doc=p.verify(args.source,deep=False)
    require(tuple(doc['members'])==NAMES,'A paired R/S batch is required')
    interaction=None
    if args.contacts:
        import interact283
        interaction=interact283.verify(args.contacts)
        require(interaction['source']==sha(args.source/'manifest.json') and
            tuple(interaction['members'])==NAMES,'Wrong P2.8.3 batch or incomplete pair')
    contexts={n:mo.setup(args.source/n,doc,n) for n in NAMES}
    check_pair(*contexts.values())
    return doc,contexts,interaction


def check_pair(r,s):
    require(r.name=='R-Pyd' and s.name=='S-Pyd' and
        r.rows[:mo.P]==s.rows[:mo.P] and r.status['pocket']==s.status['pocket'] and
        np.array_equal(r.mass,s.mass) and np.array_equal(r.edges,s.edges)
        and all(np.array_equal(v,s.groups[k]) for k,v in r.groups.items()),'Incomparable protein, ligand or groups')
    for c in (r,s):
        require(c.identity['cip']=={'13':c.name[0]} and
                c.identity['H28_H29_reference']==([28,29] if c.name==NAMES[0] else [29,28]),
                'CIP or H28/H29 mismatch')
        for i,v in enumerate(c.lig):
            j=int(v['reference_row'])-1
            match=r.lig[j]
            require(v['element']==match['element'] and v['reference_parent']==match['parent_row'] and
                {int(c.lig[k-mo.P]['reference_row']) for k in c.adj[mo.P+i]}==
                {k-mo.P+1 for k in r.adj[mo.P+j]},'Non-isomorphic ligand reference at '+v['atom'])
        require(len(c.groups['Backbone'])==1437 and len(c.groups['C_alpha'])==479 and
            len(c.groups['LIG_Heavy'])==26,'Wrong common group counts')


def key_ids(rows):
    def index(site,name):
        picks=[i for i,v in enumerate(rows) if mo.site(v)==site and v['atom']==name]
        require(len(picks)==1,'Missing or ambiguous distance atom')
        return picks[0]
    return [index('B:173','NE1'),index('D:91','OH')],index('L:1','O16')


def collect(args,c,ref,doc,interaction,d):
    n=c.name
    ca=c.groups['C_alpha']
    fit=c.groups[FIT[args.fit]]
    d.mkdir()
    import shutil
    for f in DATA:
        shutil.copyfile(args.source/n/f,d/f)
    np.savez_compressed(d/'references.npz',production_A=c.ref,docking_A=c.dock,reference_A=c.target,mass_Da=c.mass)
    clock=doc['clock']
    dt=clock['dt_ps']*clock['intervals_steps']['nstxout-compressed']
    selected=[i for i in range(1,c.status['count']+1) if args.start_ps<i*dt<=args.end_ps][::args.stride]
    count=len(selected)
    require(count>=max(10,2*args.clusters),'Too few common samples for requested clustering')
    ca_xyz=np.empty((count,len(ca),3))
    ligand=np.empty((count,42,3))
    transforms=np.empty((count,4,3))
    distances=np.empty((count,2))
    stamps=[]
    metrics=[]
    a,b=key_ids(c.rows)
    masks=None
    if interaction:
        member=interaction['members'][n]
        require(member['task']==c.status['task'] and member['identity']==c.identity and
            member['pocket']==c.status['pocket'] and all(sha(args.contacts/n/f)==sha(d/f) for f in DATA[:-1]),
            'Interaction identity changed')
        with np.load(args.contacts/n/'fingerprints.npz',allow_pickle=False) as fp:
            pos=np.array(selected)-member['first']['row']
            require(pos.min()>=0 and pos.max()<member['count'] and np.array_equal(fp['row'][pos],selected),
                    'Interaction window does not cover selected frames')
            masks=fp['masks'][pos]
            contact_times={k:fp[k][pos] for k in ('step','part','relative_ps')}
        sites=read(args.contacts/n/'features.json')['keys']
        require(sites==[mo.site(c.rows[i]) for i in ca],'Wrong interaction residue order')
    for ix,x,box,saved in p.decoded(args.source,doc,n):
        i=len(stamps)
        if i==count or ix['row']!=selected[i]:
            continue
        if masks is not None:
            require(all(ix[k]==v[i] for k,v in contact_times.items()),'Interaction clock mismatch')
        try:
            drift,dh,vol=c.tracker.validate(x)
            tr=p.b.fit(x,ref,fit,None)
            y=p.b.transform(x,tr)
            ca_xyz[i]=y[ca]
            ligand[i]=y[mo.P:]
            transforms[i]=tr
            distances[i]=np.linalg.norm(y[a]-y[b],axis=1)
            err=float(np.max(abs((y-tr[3])@tr[:3].T-x)))
            require(err<1.e-8 and np.linalg.det(tr[:3])>.999999,'Reflected or inconsistent transformation')
            metrics.append([np.linalg.det(tr[:3]),err,drift,dh,vol])
            stamps.append(ix)
        except Exception as ex:
            raise ValueError('%s row %d: %s'%(n,ix['row'],ex)) from ex
        if len(stamps)%5000==0:
            print(n,len(stamps),'aligned and identity checked',flush=True)
    require(len(stamps)==count,'Frame selection mismatch')
    matrix=np.asarray(metrics)
    np.savez_compressed(d/'transforms.npz',matrices=transforms,
        **{k:np.array([ix[k] for ix in stamps]) for k in TIME})
    return SimpleNamespace(n=n,ca=ca_xyz,lig=ligand,tr=transforms,dist=distances,masks=masks,times=stamps,
        qc=dict(count=count,identity=c.identity,task=c.status['task'],pose_id=c.status['pose_id'],
            reference_H28_H29=c.identity['H28_H29_reference'],pocket=c.status['pocket'],
            min_det=float(matrix[:,0].min()),max_inverse_A=float(matrix[:,1].max()),
            max_bond_change_A=float(matrix[:,2].max()),max_H_change_A=float(matrix[:,3].max()),
            min_abs_C9_volume=float(abs(matrix[:,4]).min()),parts=sorted({v['part'] for v in stamps}),
            first_ps=stamps[0]['relative_ps'],last_ps=stamps[-1]['relative_ps']))


def check_times(data):
    a,b=data.values()
    require(len(a.times)==len(b.times) and all(all(u[k]==v[k] for k in TIME if k!='part')
            for u,v in zip(a.times,b.times)),'R/S time windows differ')


def verify_rep(prefix,c,tr,stamp,source_digest):
    with np.load(prefix.with_suffix('.npz'),allow_pickle=False) as f:
        x,y,box=f['whole_A'],f['aligned_A'],f['source_box_A']
        require(p.audit.tr.digest(x,box)==source_digest and np.allclose(p.b.transform(x,tr),y,rtol=0,atol=1.e-8)
            and all(f[k].item()==v for k,v in stamp.items()),'Changed representative or stamp')
    c.tracker.validate(x)
    c.tracker.validate(y)
    pdb=[v for v in prefix.with_suffix('.pdb').read_text('ascii').splitlines() if v.startswith(('ATOM  ','HETATM'))]
    require(len(pdb)==mo.N and all(int(line[6:11])==i+1 and line[12:16].strip()==r['atom'] and
        line[21]==r['chain'] and int(line[22:26])==int(r['resid']) and line[17:20].strip()==r['residue']
        for i,(r,line) in enumerate(zip(c.rows,pdb))),'PDB atom or residue order changed')
    xyz=np.array([[float(line[k:k+8]) for k in (30,38,46)] for line in pdb])
    require(abs(xyz-y).max()<.000501,'PDB precision or geometry mismatch')
    c.tracker.validate(xyz)
    sdf=prefix.with_suffix('.sdf').read_text('ascii')
    require(sdf.split('>  <R_reference_rows>\n')[-1].splitlines()[0].split()==[v['reference_row'] for v in c.lig],
        'SDF charge reference rows differ from the member map')
    mol=Chem.MolFromMolBlock(sdf.split('$$$$')[0],removeHs=False)
    require(mol is not None and mol.GetNumAtoms()==42 and labels(stereo(mol))==c.identity['cip']
        and all(r.GetSymbol()==c.lig[i]['element'] and r.GetAtomMapNum()==i+1
            and {j.GetIdx()+mo.P for j in r.GetNeighbors()}==c.adj[mo.P+i] for i,r in enumerate(mol.GetAtoms()))
        and all(mol.GetBondBetweenAtoms(b.GetBeginAtomIdx(),b.GetEndAtomIdx()).GetBondType()==b.GetBondType()
            for b in c.mol.GetBonds())
        and abs(mol.GetConformer().GetPositions()-y[mo.P:]).max()<.000051,'SDF graph, CIP or H positions changed')
    return y


def write_rep(prefix,c,x,y,box,stamp,tr):
    digest=p.audit.tr.digest(x,box)
    np.savez_compressed(prefix.with_suffix('.npz'),whole_A=x,aligned_A=y,source_box_A=box,**stamp)
    lines=export281.pdb(c.rows,y).splitlines()[1:-1]
    lines.insert(0,'REMARK   SYNTHETIC SOLUTE DISPLAY COPY. FRAME %d STEP %d. NO PBC.'%(stamp['row'],stamp['step']))
    for i in range(mo.P,mo.N):
        lines.append('CONECT%5d'%(i+1)+''.join('%5d'%(j+1) for j in sorted(c.adj[i])))
    save(prefix.with_suffix('.pdb'),'\n'.join(lines+['END','']))
    mol=p.b.placed(c.mol,y[mo.P:])
    mol.SetProp('_Name','SYNTHETIC '+c.name+' frame '+str(stamp['row']))
    for i,at in enumerate(mol.GetAtoms(),1):
        at.SetAtomMapNum(i)
    save(prefix.with_suffix('.sdf'),Chem.MolToMolBlock(mol)+'\n>  <R_reference_rows>\n'+
        ' '.join(v['reference_row'] for v in c.lig)+'\n\n$$$$\n')
    verify_rep(prefix,c,tr,stamp,digest)
    return digest


def extract(args,c,doc,v,d,requested,projections):
    folder=d/'representatives'
    folder.mkdir()
    pending={}
    for tag,index in requested.items():
        pending.setdefault(v.times[index]['row'],[]).append((tag,index))
    result=[]
    for ix,x,box,m in p.decoded(args.source,doc,c.name):
        row=ix['row']
        for tag,index in pending.pop(row,[]):
            require(ix==v.times[index],'Changed representative source')
            tr=v.tr[index]
            y=p.b.transform(x,tr)
            require(np.max(abs(v.ca[index]-y[c.groups['C_alpha']]))<1.e-9 and
                np.max(abs(v.lig[index]-y[mo.P:]))<1.e-9,'Wrong extracted frame')
            digest=write_rep(folder/tag,c,x,y,box,ix,tr)
            result.append(dict(id=tag,member=c.name,source_digest=digest,**projections[index]))
        if not pending:
            break
    require(not pending and len(result)==len(requested),'Incomplete representative set')
    result.sort(key=lambda r:r['id'])
    table(d/'representatives.csv',result)
    return result

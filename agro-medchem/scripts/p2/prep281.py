"""P2.8.1 ordered synthetic production analysis. No simulation or execution interface."""
import argparse,csv,gzip,sys,shutil,tempfile,time
from pathlib import Path
import numpy as np
import groups281 as g,pbc281 as b
from groups281 import audit,w
from mw import read,save,table,sha,require

SCHEMA='agro-281-fits-preview-1'
FLAGS=dict(audit.FLAGS,physical_analysis=False,synthetic_only=True)
seal=w.r.src.sealed
HAND='agro-281-solute-preview-1'


def fresh(out,*sources):
    require(not out.exists() and not out.is_symlink() and
            all(p.resolve() not in out.resolve().parents for p in sources),'Choose a fresh directory outside inputs')
    out.parent.mkdir(parents=True,exist_ok=True)


def commit(temp,out):
    for attempt in range(10):
        try:
            require(not out.exists() and not out.is_symlink(),'Destination exists')
            temp.rename(out)
            break
        except PermissionError as exc:
            if getattr(exc,'winerror',None) not in (5,32,33) or attempt==9:
                raise
            time.sleep(min(.5,.02*2**attempt))


def reference(c,source,choice):
    if choice=='production':
        return
    if choice=='first' or choice.startswith('step-'):
        tick=c.clock['initial_step']+c.clock['intervals_steps']['nstxout-compressed']
        target=tick if choice=='first' else int(choice[5:])
        for ix,x,cell in audit.tr.solute(source):
            if int(ix['step'])==target:
                c.ref=x
                return
        raise ValueError('Reference step unavailable')
    if choice=='mean':
        avg=np.zeros_like(c.ref)
        count=0
        for ix,x,cell in audit.tr.solute(source):
            avg+=b.transform(x,b.fit(x,c.ref,c.groups['Backbone']))
            count+=1
        c.ref=avg/count
        return
    raise ValueError('Use production, first, mean or step-ABSOLUTE_STEP')


def external_reference(c,t,path,digest):
    """Require one whole, ordered 3ABV BCD + ligand PDB. No automatic remapping or hydrogen addition."""
    require(path.is_file() and not path.is_symlink() and path.suffix.lower()=='.pdb','Expected labelled PDB')
    atoms=[v for v in path.read_text('ascii').splitlines() if v.startswith(('ATOM  ','HETATM'))]
    require(len(atoms)==g.N,'Need a single 7590-atom solute model')
    for i,(line,r) in enumerate(zip(atoms,c.rows),1):
        require(len(line)>=78 and int(line[6:11])==i and line[12:16].strip()==r['atom'] and
            line[16]==' ' and line[17:20].strip()==r['residue'] and line[21]==r['chain'] and
            int(line[22:26])==int(r['resid']) and line[26]==' ' and line[76:78].strip()==r['element'].upper(),
            'Reference PDB row differs at '+str(i))
    q=np.asarray([[float(s[k:k+8]) for k in (30,38,46)] for s in atoms],float)
    require(np.isfinite(q).all() and sha(path)==digest,'Nonfinite or changed PDB reference')
    t.validate(q)
    return q


def write_maps(dest,c):
    save(dest/'solute.ndx',g.ndx(c.groups))
    groups={k:(v+1).tolist() for k,v in c.groups.items()}
    save(dest/'groups.json',groups)
    table(dest/'solute.csv',[dict({k:v for k,v in r.items() if k not in
            ('x_A','y_A','z_A','charge_e')},mass_Da=float(m)) for r,m in zip(c.rows,c.mass)])
    table(dest/'bonds.csv',[dict(first=int(i+1),second=int(j+1),kind='CONSTR' if k>=len(c.edges)-len(c.h)
                                  else 'BONDS') for k,(i,j) in enumerate(c.edges)])
    return {k:len(v) for k,v in groups.items()}


def member(a,n,doc,root):
    src=a.source/n
    dest=root/n
    dest.mkdir()
    c=g.context(a.source,a.checked,a.dry,n,doc,a.pocket)
    t=b.Tracker(c,a.margin_A,a.max_jump_A)
    start=c.ref
    if a.reference_pdb:
        c.ref=external_reference(c,t,a.reference_pdb,a.pdb_sha256)
    else:
        reference(c,src,a.reference)
    choices=a.fit or list(g.DEFAULT)
    for fname in ('index.csv.gz','solute.npz','atoms.csv','original-atoms.csv','original-pose.sdf','system-map.csv.gz'):
        shutil.copyfile(src/fname,dest/fname)
    selected=write_maps(dest,c)
    np.savez_compressed(dest/'references.npz',production_A=start,reference_A=c.ref,docking_A=c.dock,
                        production_box_A=c.box0,mass_Da=c.mass)
    rows=[]
    mats=[]
    corrections=[]
    max_orth=0.
    laststep=None
    begin=audit.analyze(a.source,n)
    ordered=np.asarray([int(u['system_row']) for u in c.rows])
    for i,(ix,x,box) in enumerate(begin):
        step=int(ix['step'])
        part=int(ix['part'])
        try:
            y,lifts,q=t.step(ordered,x,box,step,part)
            matrix=b.transforms(c,y,choices,a.mass_weighted)
        except Exception as exc:
            raise ValueError('%s step %d part %d %s'%(n,step,part,exc)) from exc
        if lifts.any():
            ids=np.flatnonzero(lifts.any(axis=1))
            corrections.extend((i,j,*lifts[j]) for j in ids)
        q.update(step=step,relative_ps=float(ix['relative_ps']),time_ps=float(ix['time_ps']),part=part,
                 whole_sha256=audit.tr.digest(y,box))
        rows.append(q)
        mats.append(matrix)
        laststep=step
        if (i+1)%2500==0:
            print(n,i+1,'frames checked',flush=True)
    require(laststep==c.clock['target_step'] and len(rows)==c.status['series']['frames']['count'],
            'Invalid analysis endpoint')
    m=np.asarray(mats)
    rotations=m[:,:,:3,:]
    max_orth=float(np.max(abs(rotations.transpose(0,1,3,2)@rotations-np.eye(3))))
    np.savez_compressed(dest/'transforms.npz',matrix=m,steps=[r['step'] for r in rows],
                         shifts=np.asarray(corrections,dtype=np.int64).reshape(-1,5))
    audit.cp.store(dest,'geometry',rows)
    after=[dict(step=r['step'],relative_ps=r['relative_ps'],part=r['part']) for r in rows if r['part_boundary']]
    require(len(after)==int(bool(c.status['recovery'])),'Wrong number of recovery joins')
    q=dict(member=n,task=c.status['task'],pose_id=c.status['pose_id'],identity=c.identity,upstream='TEST_COMPLETE',
        count=len(rows),groups=selected,pocket=c.keys,mass_Da=float(c.mass.sum()),bonds=len(c.edges),
        constrained_hydrogens=len(c.h),orientation_checks=len(t.centers),recovery=c.status['recovery'],
        transitions=after,corrected_frames=sum(r['shifted_atoms']>0 for r in rows),
        corrected_atoms=len(corrections),max_orthogonality_error=max_orth,
        minimum_determinant=float(np.linalg.det(rotations).min()),
        max_bond_change_A=max(r['max_bond_delta_A'] for r in rows),
        max_hydrogen_change_A=max(r['max_H_delta_A'] for r in rows),
        max_step_A=max(r['max_com_step_A'] for r in rows),min_gap_A=min(r['min_image_gap_A'] for r in rows),
        native_contacts={key:[min(r[key+'_native_CA10'] for r in rows),max(r[key+'_native_CA10'] for r in rows)]
                         for key in ('BC','BD','CD')},
        origin={k:sha(src/k) for k in ('index.csv.gz','solute.npz','atoms.csv','original-atoms.csv',
                'original-pose.sdf','system-map.csv.gz')},synthetic_analysis=True,analysis_ready=False,
        charge_source='ZERO_PLACEHOLDER',physical_restart=False)
    save(dest/'result.json',q)
    return q


def handoff(info,n):
    q=info['members'][n]
    return dict(schema=HAND,**FLAGS,source=info['source'],task=q['task'],member=n,
        scope='SYNTHETIC_SOLUTE_ONLY',charge_source='ZERO_PLACEHOLDER',synthetic_analysis=True,
        identity=q['identity'],frames=q['count'],clock=info['clock'],selection_groups=q['groups'],
        transforms=info['fits'],reference=info['reference'],mass_weighted=info['mass_weighted'],
        axes='row vectors x @ matrix[:3] + matrix[3]',length='angstrom',box='whole only, lattice row vectors',
        solvent=False,reader='prep281.frames',permitted_views=['whole','centered',*info['fits']])


def matrix_data(d,info):
    with np.load(d/'transforms.npz',allow_pickle=False) as f:
        m,steps,shifts=f['matrix'],f['steps'],f['shifts']
    clock=info['clock']
    grid=np.arange(clock['initial_step']+clock['intervals_steps']['nstxout-compressed'],
            clock['target_step']+1,clock['intervals_steps']['nstxout-compressed'])
    require(np.array_equal(steps,grid) and m.shape==(len(grid),len(info['fits']),4,3)
        and np.isfinite(m).all() and shifts.ndim==2 and shifts.shape[1]==5
        and np.issubdtype(shifts.dtype,np.integer),'Corrupt transform table')
    r=m[:,:,:3,:]
    require(np.max(abs(r.transpose(0,1,3,2)@r-np.eye(3)))<1e-9 and
            np.max(abs(np.linalg.det(r)-1))<1e-9,'Non-rigid or reflected output')
    require(not shifts.size or (min(shifts[:,0])>=0 and max(shifts[:,0])<len(grid) and min(shifts[:,1])>=0 and
        max(shifts[:,1])<g.N and np.all(np.diff(shifts[:,0]*g.N+shifts[:,1])>0)),'Bad imaging corrections')
    return m,steps,shifts


def decoded(root,info,n):
    d=root/n
    m,steps,shifts=matrix_data(d,info)
    pos=0
    clock=info['clock']
    rec=info['members'][n]['recovery']
    with gzip.open(d/'geometry.csv.gz','rt',encoding='ascii',newline='') as fp:
        rows=csv.DictReader(fp)
        values=audit.tr.solute(d)
        for i,step in enumerate(steps):
            ix,x,box=next(values)
            q=next(rows,None)
            start=pos
            while pos<len(shifts) and shifts[pos,0]==i:
                pos+=1
            if pos>start:
                delta=shifts[start:pos]
                x[delta[:,1]]+=delta[:,2:]@box
            stamp=audit.sim.stamp(clock,int(step))
            part=3 if rec and step>rec['checkpoint_step'] else 2
            require(q and int(ix['part'])==int(q['part'])==part and all(float(ix[k])==float(q[k])==v
                    for k,v in stamp.items()) and q['whole_sha256']==audit.tr.digest(x,box) and
                    q['C13']==n[0] and float(q['C9_volume6_A3'])*info['members'][n]['identity']['c9_sign']>0 and
                    [int(q['H28_reference']),int(q['H29_reference'])]==info['members'][n]['identity']['H28_H29_reference'],
                    'Frame provenance changed at '+str(step))
            yield dict(stamp,part=part,row=i+1),x,box,m[i]
        require(next(rows,None) is None and next(values,None) is None,'Trailing records')


def verify(root,deep=True):
    info=seal(root)
    require(info['schema']==SCHEMA and all(info[k]==v for k,v in FLAGS.items()) and
        tuple(info['members'])==tuple(n for n in audit.NAMES if n in info['members']) and info['members']
        and info['fits'] and len(set(info['fits']))==len(info['fits']) and
        all(k in g.FITS for k in info['fits']) and not any(f.suffix.lower() in
        ('.tpr','.cpt','.trr','.xtc','.edr','.chk') for f in root.rglob('*')),'Invalid preview archive')
    for n,q in info['members'].items():
        d=root/n
        require(read(d/'result.json')==q and q['member']==n and q['synthetic_analysis'] and not q['analysis_ready']
            and q['count']==info['clock']['xtc_intervals'] and q['charge_source']=='ZERO_PLACEHOLDER' and
            read(d/'handoff.json')==handoff(info,n) and all(sha(d/k)==v for k,v in q['origin'].items()),
            'Wrong handoff, pose or member')
        rows=w.csvrows(d/'solute.csv')
        lig=w.csvrows(d/'atoms.csv')
        audit.validate_map(lig,n,dict(q,reference_H28_H29=q['identity']['H28_H29_reference']))
        require(len(rows)==g.N and all(int(v['system_row'])==i==int(v['dump_index'])+1 and float(v['mass_Da'])>0
            for i,v in enumerate(rows,1)) and all(u['atom']==v['atom'] and u['parent_system']==v['parent_system']
            and u['reference_row']==v['reference_row'] for u,v in zip(rows[g.P:],lig)),'Bad analysis map')
        groups=read(d/'groups.json')
        regen,_=g.selections(rows,np.array(groups['Original_Pocket_Backbone'])-1,q['pocket'])
        require({k:(v+1).tolist() for k,v in regen.items()}==groups and g.ndx(regen)==(d/'solute.ndx').read_text('utf8')
                and q['groups']=={k:len(v) for k,v in groups.items()},'Wrong selections')
        if deep:
            with np.load(d/'references.npz',allow_pickle=False) as ref:
                ref0,dock,mass=ref['reference_A'],ref['docking_A'],ref['mass_Da']
            require(np.array_equal(mass,[float(v['mass_Da']) for v in rows]),'Mass map changed')
            for ix,x,box,m in decoded(root,info,n):
                if ix['row'] in (1,q['count']) or ix['row']%500==0 or any(t['step']==ix['step'] for t in q['transitions']):
                    for j,key in enumerate(info['fits']):
                        want=b.fit(x,dock if key=='docking' else ref0,regen[g.FITS[key]],
                                   mass if info['mass_weighted'] else None)
                        require(np.allclose(want,m[j],rtol=0,atol=1.e-8),'Fit differs from indicated group')
    return info


def views(x,box,m,choices,name):
    if name=='whole':
        return x,box
    if name=='centered':
        return x+box.sum(0)/2-x[:g.P].mean(0),box
    require(name in choices,'Unavailable fit '+name)
    matrix=m[choices.index(name)]
    return b.transform(x,matrix),None


def frames(root,member,view='whole'):
    """Verified synthetic coordinates in A. Rotated coordinates have no PBC box."""
    info=verify(root,deep=False)
    require(member in info['members'],'No analysis handoff for this member')
    for ix,x,box,m in decoded(root,info,member):
        y,cell=views(x,box,m,info['fits'],view)
        yield ix,y,cell


def preview(a):
    fresh(a.out,a.source,a.checked,a.dry)
    choices=a.fit or list(g.DEFAULT)
    if a.reference_pdb:
        require(a.member and a.reference=='production' and set(choices)!={'docking'},
                'Use --reference-pdb with one --member and at least one non-docking fit, without --reference')
        a.pdb_sha256=sha(a.reference_pdb)
        a.reference='external-PDB-sha256-'+a.pdb_sha256
    require(len(set(choices))==len(choices),'Repeated fit')
    paths=[a.source,a.checked,a.dry]
    hashes=[sha(p/'manifest.json') for p in paths]
    doc=g.sources(*paths)
    names=doc['accepted'] if a.member is None else [a.member]
    require(set(names)<=set(doc['accepted']),'Requested member lacks a full synthetic handoff')
    info=dict(schema=SCHEMA,**FLAGS,clock=doc['clock'],route=doc['route'],source=hashes[0],checked=hashes[1],
        dry=hashes[2],fits=choices,reference=a.reference,mass_weighted=a.mass_weighted,margin_A=a.margin_A,
        max_jump_A=a.max_jump_A,members={},excluded={n:doc['members'][n]['source_state']
            if n not in doc['accepted'] else 'NOT_REQUESTED' for n in audit.NAMES if n not in names})
    with tempfile.TemporaryDirectory(dir=str(a.out.parent),prefix='analysis281_') as work:
        root=Path(work)/'out'
        root.mkdir()
        for n in names:
            print(n,'verifying source and tracking ordered frames',flush=True)
            info['members'][n]=member(a,n,doc,root)
            save(root/n/'handoff.json',handoff(info,n))
        table(root/'summary.csv',[{k:r[k] for k in ('member','count','bonds','constrained_hydrogens',
            'orientation_checks','corrected_frames','max_step_A','max_bond_change_A','max_hydrogen_change_A',
            'minimum_determinant','max_orthogonality_error','synthetic_analysis','analysis_ready')}
            for r in info['members'].values()])
        require(all(seal(p) and sha(p/'manifest.json')==h for p,h in zip(paths,hashes)),'Changed input archive')
        receipt=w.r.minimize.publish(root,info)
        require(verify(root)==receipt,'Analysis publication check failed')
        commit(root,a.out)
    return info


def parser():
    cli=argparse.ArgumentParser(description=__doc__,allow_abbrev=False)
    sub=cli.add_subparsers(dest='action',required=True)
    p=sub.add_parser('preview',allow_abbrev=False)
    for key in ('source','checked','dry','out'):
        p.add_argument('--'+key,required=True,type=Path,action=w.r.prod.Once)
    p.add_argument('--fit',action='append',choices=list(g.FITS))
    p.add_argument('--mass-weighted',action='store_true')
    p.add_argument('--reference-pdb',type=Path,action=w.r.prod.Once)
    p.add_argument('--reference',default='production',help='production, first, mean or step-ABSOLUTE_STEP')
    p.add_argument('--pocket',action='append',help='Repeat chain:resid, e.g. B:173')
    p.add_argument('--member',choices=audit.NAMES)
    p.add_argument('--margin-A',type=float,default=.5)
    p.add_argument('--max-jump-A',type=float)
    sub.add_parser('verify',allow_abbrev=False).add_argument('--check',required=True,type=Path)
    return cli


if __name__=='__main__':
    try:
        a=parser().parse_args()
        d=verify(a.check) if a.action=='verify' else preview(a)
        print('P2.8.1 SYNTHETIC SOLUTE ONLY | 0 steps |',list(d['members']),d['fits'])
    except Exception as exc:
        sys.exit('P2.8.1 REVIEW '+str(exc))

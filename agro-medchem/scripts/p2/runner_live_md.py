"""Guarded real serial GROMACS execution, state verification and trajectory export."""
from contextlib import contextmanager
import hashlib
import gzip
import json
import os
import re
import shutil
import struct
import time
import numpy as np
from rdkit import Chem
from assets_live_md import N, NPROT, MEMBERS, read, save, sha, require
from bundle_live_md import SCHEMA, TOPICS, invoke, protocol, mdp, tpr_check
from poses import validate_xyz
from energy_live_md import xvg, temperature_check
import checkpoint262 as cp
import static251 as check


def digest(f):
    h=hashlib.sha256()
    with f.open('rb') as stream:
        for block in iter(lambda: stream.read(1<<20),b''):
            h.update(block)
    return h.hexdigest()


def real_evidence(doc):
    require(doc.get('schema')==SCHEMA and tuple(doc.get('members',{}))==MEMBERS
            and not any(doc.get(k) for k in ('synthetic','synthetic_only','preview','preview_only'))
            and doc.get('mode','live') not in ('preview','synthetic','dry-run'),
            'Not a live R/S assembly. Use the preview tools for synthetic inputs')


def check_seal(wd,s,signature):
    prior=read(wd/(s+'-pass.json'))
    require(prior.get('signature')==signature and prior.get('stage')==s and prior.get('member')==wd.name,
            'Incorrect acceptance record for '+wd.name+' '+s)
    report=prior.get('report',{})
    files=report.get('files',{})
    required={s+ext for ext in ('.tpr','.gro','.log','.edr')}
    if not s.startswith('em'):
        required.update((s+'.cpt',s+'.xtc'))
        require(report.get('trajectory',{}).get('sha256')==files.get(s+'.xtc')
                and report.get('checkpoint',{}).get('sha256')==files.get(s+'.cpt'),
                'Inconsistent trajectory or checkpoint receipt for '+s)
    require(set(files)==required and report.get('endpoint',{}).get('sha256')==files[s+'.gro']
            and report['endpoint'].get('ligand_cip_and_local_order') is True and
            all((wd/k).is_file() and not (wd/k).is_symlink() and digest(wd/k)==h for k,h in files.items()),
            'Missing or modified accepted outputs for '+wd.name+' '+s)
    return prior


def approved(doc,path,review):
    real_evidence(doc)
    def unique(items):
        data=dict(items)
        require(len(data)==len(items),'Duplicate key in review')
        return data
    decision=json.loads(review.read_text('utf-8-sig'),object_pairs_hook=unique)
    require(doc['schema']==SCHEMA and tuple(doc['members'])==MEMBERS and doc['resp2']['delta']==.5
        and doc['resp2']['job_sha256']==doc['job_sha256'] and set(decision)=={'evidence_sha256','decisions'}
        and decision['evidence_sha256']==sha(path) and set(decision['decisions'])==set(TOPICS),
        'Review belongs to different evidence')
    for topic,v in decision['decisions'].items():
        require(set(v)=={'decision','reviewer','reason'} and v['decision']=='approved'
                and all(isinstance(v[k],str) and v[k].strip() for k in ('reviewer','reason')),
                'Unresolved decision '+topic)


def verify(root,doc):
    for name,info in doc['members'].items():
        wd=root/name
        require(not wd.is_symlink() and not any(f.is_symlink() for f in wd.iterdir()),'Links in work folder')
        for k,h in info['files'].items():
            require((wd/k).parent==wd and digest(wd/k)==h,'Changed assembly input '+str(wd/k))
        plan=info['protocol']
        seed=plan['nvt']['mdp']['gen-seed']
        require(plan==protocol(doc['route'],doc['barostat'],seed) and all(
            (wd/(s+'.mdp')).read_text()==mdp(v['mdp']) for s,v in plan.items()),'Changed execution settings')
        pose=read(wd/'pose.json')
        require(pose['engine']=='vina' and pose['pose_id']==info['pose_id'] and sha(wd/'pose.sdf')==info['sha256']
                and info['assembly']['static']['atom_order_charge_verified'],'Unverified assembly')


@contextmanager
def exclusive(root):
    # Kernel locks survive neither a crash nor reboot, unlike a sentinel file.
    with (root/'worker.lock').open('a+b') as f:
        f.seek(0)
        if os.name=='nt':
            import msvcrt
            msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
        else:
            import fcntl
            fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
        try:
            yield
        finally:
            if os.name=='nt':
                f.seek(0)
                msvcrt.locking(f.fileno(),msvcrt.LK_UNLCK,1)
            else:
                fcntl.flock(f,fcntl.LOCK_UN)


def event(root,member,stage,kind,**fields):
    item=dict(unix=time.time(),member=member,stage=stage,event=kind,**fields)
    s=json.dumps(item,ensure_ascii=False,allow_nan=False)
    with (root/'events.jsonl').open('a',encoding='utf8') as f:
        f.write(s+'\n')
    print(s,flush=True)


def step_clock(p):
    return p.get('init-step',0),p.get('init-step',0)+p['nsteps']


def state(gmx,wd,s,p,n,final):
    cpt=wd/(s+'.cpt')
    cp.inspect_binary(cpt)
    lib=gmx.resolve().parent.parent/'share/gromacs/top'
    text,_=cp.dump((gmx,lib),wd,'-cp',cpt.name)
    start,end=step_clock(p)
    step=int(cp.scalar(text,'step'))
    t=float(cp.scalar(text,'t'))
    require('SYNTHETIC' not in text and int(cp.scalar(text,'#atoms'))==n
            and int(cp.scalar(text,'#T-coupling groups'))==2 and int(cp.scalar(text,'integrator'))==0
            and start<step<=end and abs(t-step*p['dt'])<=max(1.e-5,abs(t)*1.e-6),
            'Wrong checkpoint system, stage clock or state')
    if final:
        require(step==end,'Incomplete checkpoint. Use --resume after a clean interruption')
    else:
        require(step<end,'Checkpoint is at the endpoint. Inspect output before continuation')
    box=check.vectors(text,'box',3)
    x=cp.vector(text,'x',n)
    v=cp.vector(text,'v',n)
    require(np.linalg.det(box)>0 and np.max(abs(v))<1000 and np.std(v)>.001,
            'Invalid box or velocities')
    files=re.findall(r'(?m)^output filename = (.+)$',text)
    require(set(k.strip() for k in files)=={s+ext for ext in ('.log','.edr','.xtc')},
            'CPT does not describe the expected stage outputs')
    # GROMACS -append checks output offsets and checksums, and fails on any mismatch.
    return (x,v,box),dict(sha256=sha(cpt),step=step,time_ps=t,box_nm=box.tolist())


def inheritance(gmx,wd,s,previous,p,n,prev_p):
    (xp,vp,bp),meta=state(gmx,wd,previous,prev_p,n,True)
    lib=gmx.resolve().parent.parent/'share/gromacs/top'
    text,_=cp.dump((gmx,lib),wd,'-s',s+'.tpr')
    require(meta['step']==p['init-step'],'Incorrect stage start step')
    info=dict(source_cpt_sha256=meta['sha256'])
    for k,old,size in [('box',bp,3),('x',xp,n),('v',vp,n)]:
        arr=check.vectors(text,k,size)
        info[k+'_max_abs']=cp.compare(old,arr,k,atol=2.e-5)
    return info


def xtc_index(path,n,start,end,stride):
    """Read every XTC header and frame span. gmx check independently decodes the coordinates."""
    size=path.stat().st_size
    count=0
    with path.open('rb') as f:
        while f.tell()<size:
            raw=f.read(92)
            require(len(raw)==92,'Truncated XTC header')
            magic,natoms,step,t=struct.unpack_from('>iiif',raw)
            box=np.array(struct.unpack_from('>9f',raw,16)).reshape(3,3)
            repeated,precision=struct.unpack_from('>if',raw,52)
            length=struct.unpack_from('>i',raw,88)[0]
            require(magic==1995 and natoms==repeated==n and abs(precision-1000)<.001
                    and length>0 and np.isfinite(box).all() and np.linalg.det(box)>0,
                    'Wrong XTC atom count, matrix, precision or payload')
            require(step==start+count*stride and abs(t-step*.002)<.01,
                    f'Duplicate, missing or off-clock XTC frame {count}, step {step}')
            f.seek((length+3)//4*4,1)
            count+=1
        require(f.tell()==size and count==(end-start)//stride+1 and step==end,'Incomplete XTC endpoint')
    return dict(frames=count,atoms=n,start_ps=start*.002,end_ps=end*.002,dt_ps=stride*.002,
                sha256=digest(path))


def trajectory(gmx,wd,s,p,n):
    log=invoke(gmx,wd,['check','-f',s+'.xtc'],s+'-trajectory')
    data=log.read_text('utf8',errors='replace')
    require(not re.search(r'(?i)corrupt|truncated|fatal error|incomplete frame|non-matching',data),
            'GROMACS rejected XTC')
    return xtc_index(wd/(s+'.xtc'),n,*step_clock(p),p['nstxout-compressed'])


def endpoint(wd,s,n,cpt=None):
    lines=(wd/(s+'.gro')).read_text('ascii').splitlines()
    require(int(lines[1])==len(lines)-3==n,'Malformed endpoint structure')
    atoms=lines[2:-1]
    source=(wd/'system.gro').read_text('ascii').splitlines()[2:-1]
    require(all(a[5:15]==b[5:15] and int(a[15:20])==i%100000 for i,(a,b) in
                enumerate(zip(atoms,source),1)),'Endpoint atom names or sequence changed')
    x=np.array([[float(a[i:i+8]) for i in (20,28,36)] for a in atoms])
    require(np.isfinite(x).all(),'Nonfinite endpoint coordinates')
    box=np.array(list(map(float,lines[-1].split())))
    require(box.shape==(9,) and np.isfinite(box).all(),'Unexpected GRO cell')
    m=box[[0,3,4,5,1,6,7,8,2]].reshape(3,3)
    if cpt:
        xp,vp,bp=cpt
        v=np.array([[float(a[i:i+8]) for i in (44,52,60)] for a in atoms])
        cp.compare(m,bp,'box',atol=1.e-5)
        cp.compare(v,vp,'velocities',atol=6.e-5)
        # mdrun may reassemble molecules for final GRO output.
        diff=x-xp
        delta=diff-np.rint(diff@np.linalg.inv(m))@m
        require(np.max(abs(delta))<.0007,'CPT and GRO final coordinates disagree')
    mol=Chem.MolFromMolFile(str(wd/'pose.sdf'),removeHs=False)
    require(mol is not None,'Cannot recover input stereochemistry')
    lig=x[NPROT:N].copy()
    # Unwrap ligand on the covalent graph, without moving its pose relative to the receptor on disk.
    inv=np.linalg.inv(m)
    seen={0}
    todo=[0]
    while todo:
        i=todo.pop()
        for atom in mol.GetAtomWithIdx(i).GetNeighbors():
            j=atom.GetIdx()
            if j not in seen:
                lig[j]-=np.rint((lig[j]-lig[i])@inv)@m
                seen.add(j)
                todo.append(j)
    validate_xyz(mol,lig*10)
    return dict(sha256=sha(wd/(s+'.gro')),ligand_cip_and_local_order=True)


def thermodynamics(gmx,wd,s,p):
    keys=['Potential','Temperature','Pressure']
    if s!='nvt':
        keys+=['Density','Volume']
    keys+=['T-Protein_LIG','T-Water_and_ions']
    out=s+'-energy.xvg'
    if (wd/out).exists() and not (wd/(s+'-pass.json')).exists():
        (wd/out).rename(wd/(s+'-energy-prior-'+str(time.time_ns())+'.xvg'))
    invoke(gmx,wd,['energy','-f',s+'.edr','-o',out,'-xvg','xmgrace'],s+'-energy','\n'.join(keys+['0','']))
    vals=xvg(wd/out,['time_ps']+keys,require_legend=True)
    start,end=step_clock(p)
    time_grid=np.arange(start,end+1,p['nstenergy'])*p['dt']
    require(vals.shape==(len(time_grid),len(keys)+1) and np.isfinite(vals).all()
            and np.max(abs(vals[:,0]-time_grid))<.02,'Wrong EDR clock or missing thermodynamic terms')
    tail=vals[len(vals)//2:,1:]
    segments=np.array_split(tail,5)
    means=np.array([v.mean(0) for v in segments])
    avg=dict(zip(keys,map(float,tail.mean(0))))
    change=dict(zip(keys,map(float,means[-1]-means[0])))
    notes=[]
    temperatures={}
    for k in ('Temperature','T-Protein_LIG','T-Water_and_ions'):
        decision=temperature_check(s,tail[:,keys.index(k)],change[k])
        temperatures[k]=decision
        require(decision['ok'],'Temperature offset/drift '+k+' '+str(decision))
        if decision['transient']:
            notes.append(dict(test='intermediate_temperature_block_contrast',group=k,**decision))
    require(abs(avg[keys[-1]]-avg[keys[-2]])<2,'Group temperatures diverged')
    if s!='nvt':
        require(850<avg['Density']<1200 and avg['Volume']>0,'Unphysical density or volume')
        for k in ('Density','Volume'):
            require(abs(change[k]/avg[k])<(.01 if s=='npt1' else .005),'Unstable '+k)
        if s in ('npt','npt3','prod'):
            se=float(means[:,keys.index('Pressure')].std(ddof=1)/np.sqrt(5))
            if abs(avg['Pressure']-1)>max(5.,2*se) or se>5.:
                notes.append(dict(test='pressure_block_uncertainty',se_bar=se))
            require(abs(avg['Pressure']-1)<max(15.,4*se),'Large sustained pressure offset')
    return dict(columns=['time_ps']+keys,samples=len(vals),last_half_mean=avg,
                block_change=change,temperature_checks=temperatures,notes=notes,sha256=digest(wd/out))


def minimization(text,emtol):
    f=re.findall(r'Maximum force\s*=\s*(\S+)\s+on atom\s+(\d+)',text)
    energy=re.findall(r'Potential Energy\s*=\s*(\S+)',text)
    require(f and energy,'Missing EM convergence record')
    fmax,atom=f[-1]
    potential=float(energy[-1])
    require(np.isfinite(potential) and 0<=float(fmax)<=emtol,
            f'Unconverged minimization. Fmax {fmax} at atom {atom}, limit {emtol}')
    return dict(max_force=float(fmax),max_force_atom=int(atom),potential_kJ_mol=potential)


def complete(gmx,wd,s,p,n):
    log=(wd/(s+'.log')).read_text('utf-8',errors='replace')
    require('Finished mdrun' in log and not re.search(
        r'(?i)LINCS WARNING|constraint error|fatal error|could not be settled|non-finite|(?:^|\s)nan(?:$|\s)',log),
        'Unfinished stage or fatal numerical instability in '+s)
    if s.startswith('em'):
        report=minimization(log+'\n'+(wd/(s+'-run.stdout')).read_text('utf8',errors='replace'),p['emtol'])
        cpt=None
    else:
        cpt,meta=state(gmx,wd,s,p,n,True)
        report=dict(checkpoint=meta,energy=thermodynamics(gmx,wd,s,p),trajectory=trajectory(gmx,wd,s,p,n))
    report['endpoint']=endpoint(wd,s,n,cpt)
    report['files']={f.name:digest(f) for f in (wd/(s+ext) for ext in
                     ('.tpr','.gro','.log','.edr','.xtc','.cpt')) if f.is_file()}
    return report


def tail(path,size=65536):
    if not path.exists():
        return ''
    with path.open('rb') as f:
        f.seek(max(0,path.stat().st_size-size))
        return f.read().decode('utf8',errors='replace')


def status(a):
    path=a.root/'evidence.json'
    doc=read(path)
    real_evidence(doc)
    review=a.root/'review-used.json'
    signature=None
    if review.exists():
        approved(doc,path,review)
        verify(a.root,doc)
        signature=dict(evidence=sha(path),review=sha(review),gromacs=doc['gromacs']['sha256'])
    events={}
    history=a.root/'events.jsonl'
    if history.is_file():
        for line in history.read_text('utf8').splitlines():
            try:
                item=json.loads(line)
            except json.JSONDecodeError:
                continue  # writer may be appending
            events[item['member'],item['stage']]=item
    result={}
    for name,info in doc['members'].items():
        out=a.root/name
        result[name]={}
        for s,record in info['protocol'].items():
            p=record['mdp']
            done=out/(s+'-pass.json')
            stage=result[name][s]={}
            txt=tail(out/(s+'.log'))
            stage['status']='PENDING'
            if done.exists() or txt:
                require(signature is not None,'Outputs without a recorded review')
                if done.exists():
                    check_seal(out,s,signature)
                    stage['status']='VERIFIED'
                else:
                    stage['status']='STARTED'
            latest=events.get((name,s),{})
            if latest.get('event')=='HOLD' and not done.exists():
                stage.update(status='HOLD',error=latest.get('error'))
            if stage['status']=='STARTED':
                steps=re.findall(r'Step\s+Time\s+(\d+)\s+(\S+)',txt)
                if steps:
                    start,end=step_clock(p)
                    step,t=steps[-1]
                    stage.update(step=int(step),time_ps=float(t),end_step=end,
                                 percent=round(100*(int(step)-start)/(end-start),3))
                stage['checkpoint_present']=(out/(s+'.cpt')).exists()
                stage['log_age_s']=round(time.time()-(out/(s+'.log')).stat().st_mtime)
                stage['log_tail']=txt.strip().splitlines()[-3:]
    return result


def compile_stage(a,wd,s,prev,plan,n,signature):
    gmx=a.gmx
    p=plan[s]['mdp']
    tpr=wd/(s+'.tpr')
    receipt=wd/(s+'-compiled.json')
    pending=wd/(s+'-grompp.json')
    source='system.gro' if prev is None else prev+'.gro'
    use_cpt=p['continuation']=='yes'
    info=dict(stage=s,signature=signature,source=sha(wd/source),mdp=sha(wd/(s+'.mdp')),
              cpt=sha(wd/(prev+'.cpt')) if use_cpt else None)
    if receipt.exists():
        old=read(receipt)
        require(a.resume and old['inputs']==info and old['tpr']==sha(tpr),
                'Existing stage needs matching --resume authorization and unchanged TPR')
        return
    require(not any((wd/(s+ext)).exists() for ext in
          ('.log','.edr','.gro','.xtc','.cpt')),'Untracked stage outputs '+str(tpr))
    cmd=['grompp','-f',s+'.mdp','-p','topol.top','-c',source,'-n','index.ndx',
         '-o',tpr.name,'-po',s+'-used.mdp']
    if 'define' in p:
        cmd+=['-r',source]
    if use_cpt:
        cmd+=['-t',prev+'.cpt']
    if pending.exists():
        require(a.resume and read(pending)==dict(inputs=info,tpr=sha(tpr)),
                'Cannot recheck an altered compilation result')
    else:
        require(not tpr.exists(),'Untracked stage TPR '+str(tpr))
        invoke(gmx,wd,cmd,s+'-compile')
        save(pending,dict(inputs=info,tpr=sha(tpr)))
    check=tpr_check(gmx,wd,s,p['nsteps'])
    if use_cpt:
        check['inheritance']=inheritance(gmx,wd,s,prev,p,n,plan[prev]['mdp'])
    save(receipt,dict(inputs=info,tpr=sha(tpr),checks=check))


def launch(a,wd,s,p,n):
    use_cpu=s=='em3' and getattr(a,'em3_cpu',False)
    cmd=['mdrun','-deffnm',s,'-ntmpi',1,'-ntomp',a.threads,'-pin','off','-cpt',10,'-nb','cpu' if use_cpu else a.gpu]
    if use_cpu:
        cmd+=['-pme','cpu','-reprod']
    elif a.gpu_id is not None:
        cmd+=['-gpu_id',a.gpu_id]
    if not s.startswith('em') and a.gpu!='auto':
        cmd+=['-pme',a.gpu]
    log=wd/(s+'.log')
    if log.exists() or (wd/(s+'.cpt')).exists():
        require(a.resume,'Found existing outputs. Inspect the stage before --resume')
        if 'Finished mdrun' in tail(log) and (wd/(s+'.gro')).exists():
            if s.startswith('em'):
                return
            try:
                state(a.gmx,wd,s,p,n,True)
                return
            except Exception:
                # mdrun also writes a final GRO for a controlled stop.
                # It can be resumed only if its actual checkpoint is valid and partial.
                pass
        require(not s.startswith('em') and (wd/(s+'.cpt')).exists(),
                'Stage lacks a usable checkpoint. Inspect partial files before a separate restart')
        _,meta=state(a.gmx,wd,s,p,n,False)
        event(a.root,wd.name,s,'RESUME',checkpoint=meta)
        cmd+=['-cpi',s+'.cpt','-append']
    else:
        require(not any((wd/(s+k)).exists() for k in ('.edr','.xtc','.gro')),'Orphaned stage outputs')
    invoke(a.gmx,wd,cmd,s+'-run',threads=a.threads)


def run(a):
    require(a.execute and 0<a.threads<=max(1,os.cpu_count() or 1),'Explicit execution and valid thread count required')
    require(a.gpu_id is None or (a.gpu!='cpu' and a.gpu_id>=0),'Invalid GPU selection')
    path=a.root/'evidence.json'
    doc=read(path)
    approved(doc,path,a.review)
    signature=dict(evidence=sha(path),review=sha(a.review),gromacs=sha(a.gmx))
    require(signature['gromacs']==doc['gromacs']['sha256'],'Use the GROMACS binary from assembly')
    if a.gpu=='gpu':
        require('CUDA' in doc['gromacs']['gpu'],'CUDA build required for explicit GPU use')
    with exclusive(a.root):
        verify(a.root,doc)
        review=a.root/'review-used.json'
        if review.exists():
            require(a.resume and sha(review)==signature['review'],'Run already started. Use matching review with --resume')
        else:
            shutil.copyfile(a.review,review)
        event(a.root,'batch','all','START',threads=a.threads,gpu=a.gpu,gpu_id=a.gpu_id,em3_cpu=a.em3_cpu,signature=signature)
        for name,member in doc['members'].items():
            wd=a.root/name
            n=member['assembly']['total_atoms']
            plan=member['protocol']
            require(a.until in plan,'Requested stage absent from this route')
            prev=None
            for s,stage in plan.items():
                seal=wd/(s+'-pass.json')
                if seal.exists():
                    require(a.resume,'Inspect prior run and use --resume')
                    check_seal(wd,s,signature)
                else:
                    try:
                        event(a.root,name,s,'PREPARE')
                        require(shutil.disk_usage(wd).free>(6 if s=='prod' else 1)*1024**3,
                                'Insufficient free space for stage')
                        compile_stage(a,wd,s,prev,plan,n,signature)
                        event(a.root,name,s,'RUN')
                        launch(a,wd,s,stage['mdp'],n)
                        report=complete(a.gmx,wd,s,stage['mdp'],n)
                        save(seal,dict(signature=signature,member=name,stage=s,report=report))
                        event(a.root,name,s,'VERIFIED',sha256=sha(seal))
                    except Exception as exc:
                        event(a.root,name,s,'HOLD',error=str(exc)[-1000:])
                        raise
                if s==a.until:
                    break
                prev=s
    return dict(status='VERIFIED_THROUGH_'+a.until,members=MEMBERS)


def extract(a):
    root=a.root
    wd=root/a.member
    doc=read(root/'evidence.json')
    member=doc['members'][a.member]
    meta=read(wd/'prod-pass.json')
    require(meta['signature']['evidence']==sha(root/'evidence.json') and meta['member']==a.member
            and meta['signature']['review']==sha(root/'review-used.json')
            and meta['signature']['gromacs']==sha(a.gmx),'Different run or analysis executable')
    approved(doc,root/'evidence.json',root/'review-used.json')
    check_seal(wd,'prod',meta['signature'])
    for k in ('pose.sdf','pose.json','protein-map.csv','charge-map.csv','index.ndx','complex.top','complex.gro','expanded.top',
              'ligand.itp','ligand_types.itp','chain_B.itp','chain_C.itp','chain_D.itp',
              'ffbonded.itp','ffnonbonded.itp','ions.itp','spce.itp'):
        require(digest(wd/k)==member['files'][k],'Modified assembly input '+k)
    out=a.out
    out.mkdir(parents=True)
    for k in ('pose.sdf','pose.json','protein-map.csv','charge-map.csv','complex.top','complex.gro','expanded.top','ligand.itp',
              'ligand_types.itp','chain_B.itp','chain_C.itp','chain_D.itp','ffbonded.itp','ffnonbonded.itp',
              'ions.itp','spce.itp'):
        shutil.copyfile(wd/k,out/k)
    # Independently preserve all original molecule blocks. A reduced TPR may lose
    # molecule boundaries, making it unsuitable for parameter comparison.
    dump=invoke(a.gmx,out,['dump','-s',(wd/'prod.tpr').absolute()],'read-prod-tpr')
    with dump.open('rb') as stream,gzip.open(out/'production-topology.txt.gz','wb') as dst:
        for line in stream:
            if line.lstrip().startswith(b'x ('):
                break
            dst.write(line)
    dump.unlink()
    shutil.copyfile(wd/'prod-pass.json',out/'production-acceptance.json')
    shutil.copyfile(root/'evidence.json',out/'md-evidence.json')
    shutil.copyfile(root/'review-used.json',out/'md-review.json')
    opts=['-s',(wd/'prod.tpr').absolute(),'-n',(wd/'index.ndx').absolute()]
    invoke(a.gmx,out,['convert-tpr',*opts,'-o','solute.tpr'],'solute-tpr','Protein_LIG\n')
    for ext in ('.xtc','.gro'):
        invoke(a.gmx,out,['trjconv',*opts,'-f',(wd/('prod'+ext)).absolute(),'-o','solute'+ext],
               'solute'+ext,'Protein_LIG\n')
    p=member['protocol']['prod']['mdp']
    index=trajectory(a.gmx,out,'solute',p,N)
    require(index['frames']==10001 and int((out/'solute.gro').read_text('ascii').splitlines()[1])==N,
            'Incomplete complex trajectory or structure')
    gro=(out/'solute.gro').read_text('ascii').splitlines()[2:-1]
    ref=(wd/'prod.gro').read_text('ascii').splitlines()[2:N+2]
    require(len(gro)==len(ref)==N and all(x[5:20]==y[5:20] for x,y in zip(gro,ref)),
            'Atom identity changed while extracting Protein_LIG')
    result=dict(member=a.member,source_run=sha(wd/'prod-pass.json'),selection='Protein_LIG',
                trajectory=index,raw_pbc=True,files={f.name:digest(f) for f in sorted(out.iterdir())})
    save(out/'handoff.json',result)
    return result

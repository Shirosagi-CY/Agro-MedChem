"""Non-restartable synthetic witnesses for same-TPR production resumption."""
import io,csv,json,gzip,hashlib
import numpy as np
import readiness as r,signals273 as sim,watch273 as watch
from mw import require,read,save,scratch,sha


def digest(b):
    return hashlib.sha256(b).hexdigest()


def key(data):
    return digest(json.dumps(data,sort_keys=True,allow_nan=False,separators=(',',':')).encode())


def encoded(rows):
    if not rows:
        return b''
    buf=io.StringIO(newline='')
    out=csv.DictWriter(buf,fieldnames=list(rows[0]),lineterminator='\n')
    out.writeheader()
    out.writerows(rows)
    return buf.getvalue().encode('ascii')


def store(root,name,rows):
    raw=encoded(rows)
    (root/(name+'.csv.gz')).write_bytes(gzip.compress(raw,compresslevel=3,mtime=0))


def data(root,name):
    with gzip.open(root/(name+'.csv.gz'),'rt',encoding='ascii',newline='') as fp:
        for row in csv.DictReader(fp):
            yield {k:v if k=='C13' else int(v) if k in ('step','H28_reference','H29_reference') else float(v)
                   for k,v in row.items()}


def prefixes(m,step,log):
    def prefix(rows):
        cut=[x for x in rows if x['step']<=step]
        require(cut and cut[-1]['step']==step,'CPT has no corresponding output boundary')
        return encoded(cut)
    tag='COMMITTED '+str(step)+'\n'
    require(log.count(tag)==1,'Missing or duplicate log checkpoint')
    files={'thermal':prefix(m.energy),'frames':prefix(m.frames),
           'log':(log.partition(tag)[0]+tag).encode('utf8')}
    return {k:dict(bytes=len(v),sha256=digest(v)) for k,v in files.items()}


def witness(plan,c,m,step,part,log,tools,kind):
    clock=plan['clock']
    job=plan['jobs'][c.name]
    tick=sim.stamp(clock,step)
    t=tick['relative_ps']
    expect=sim.full(c,t,job['signal'])
    binding=dict(member=c.name,task=job['task'],tpr=job['tpr_dump'],part=part,role=kind,ld_seed=job['ld_seed'],
                 output_prefixes=prefixes(m,step,log),**tick)
    tag='PROD-TEST-'+key(binding)[:24]
    binary=r.cp.synthetic(*expect,step,tick['time_ps'],c.name,tag,part=part,version=21)
    with scratch('cpt273_') as tmp:
        path=tmp/'test.cpt'
        path.write_bytes(binary)
        r.cp.inspect_binary(path)
        text,diagnostic=r.cp.dump(tools,tmp,'-cp',path)
    require('v21 full-reader validation' in diagnostic,'Require v21 reader for synthetic production tests')
    role='handoff' if kind=='terminal' else 'resume'
    restored,info=r.cp.parse(text,len(c.ref),c.name,tag,clock['initial_step'],clock['target_step'],
                             clock['dt_ps'],role,True)
    require(not info['outputs'] and info['part']==part and info['step']==step and
            int(r.cp.scalar(text,'energy history flags'))==0,'Wrong test state or part')
    for got,want,label in zip(restored,expect,('x','v','box')):
        r.cp.compare(got,want,label)
    ident=r.build.identity(c,restored[0],restored[2])
    require(ident['cip']==c.resolved_cip and ident['parents']==len(c.hrows) and
        ident['H28_H29_reference']==job['hydrogen_rows'] and ident['c9_sign']==job['c9_sign'] and
        ident['orientation_count']==len(c.centers),'Changed production identity')
    record=dict(binding,binary_sha256=digest(binary),identity=ident,
        coordinates=r.cp.digest(restored[0]),velocities=r.cp.digest(restored[1]),box=restored[2].tolist(),
        version=21,mode='SYNTHETIC',restartable=False,physical_history=False)
    return record,restored


def checkpoint(folder,plan,c,m,tools,steps,part,log,terminal):
    job=plan['jobs'][c.name]
    result={}
    choices=[('terminal',m.last)] if terminal else list(zip(('current','previous'),steps[::-1][:2]))
    for kind,step in choices:
        if kind=='current' and job['signal']=='missing-cpt':
            continue
        info,_=witness(plan,c,m,step,part,log,tools,kind)
        if kind=='current' and job['signal']=='bad-cpt':
            info['binary_sha256']='0'*64
        save(folder/(kind+'.json'),info)
        result[kind]=step
    return result


def restore(folder,plan,c,old,tools,previous):
    kind='previous' if previous else 'current'
    require(old['state']=='INTERRUPTED' and old['worker_stopped'] is True and old['exit_code']==0 and
            old['task']==plan['jobs'][c.name]['task'] and old['part']==2,
            'Require stopped, same-task production interruption')
    choices=old['witnesses']
    require(kind in choices and (folder/(kind+'.json')).is_file(),'No verified '+kind+' checkpoint')
    step=choices[kind]
    clock=plan['clock']
    require(clock['initial_step']<step<=old['observed_step']<clock['target_step'] and
            step in old['checkpoint_steps'] and step==old['checkpoint_steps'][-2 if previous else -1],
            'Stale or terminal checkpoint')
    raw=read(folder/(kind+'.json'))
    log=(folder/'production.log').read_text('utf8')
    m=watch.Monitor(plan,c.name)
    e=list(data(folder,'energy'))
    f=list(data(folder,'frames'))
    span=plan['tick_steps']
    ne=span//clock['intervals_steps']['nstenergy']
    nf=span//clock['intervals_steps']['nstxout-compressed']
    require(e[-1]['step']==f[-1]['step']==old['observed_step'],'Changed observed endpoint')
    for i,s in enumerate(range(clock['initial_step']+span,step+1,span)):
        m.push(e[i*ne:(i+1)*ne],f[i*nf:(i+1)*nf],s)
    proof,state=witness(plan,c,m,step,old['part'],log,tools,kind)
    require(proof==raw,'Wrong CPT generation, member, seed, source or output prefix')
    # Validate the analyzed boundary independently from the saved prefix.
    require(m.frames[-1]==sim.frame(c,clock,step,plan['jobs'][c.name]['signal']) and
            abs(np.linalg.det(state[2])-m.energy[-1]['volume_nm3'])<.06,'CPT output boundary mismatch')
    rollback=old['observed_step']-step
    receipt=dict(source_part=old['part'],new_part=old['part']+1,choice=kind,checkpoint_step=step,
        checkpoint_sha256=proof['binary_sha256'],observed_step=old['observed_step'],rollback_steps=rollback,
        rollback_ps=round(rollback*clock['dt_ps'],8),target_step=clock['target_step'],
        remaining_steps=clock['target_step']-step,discarded_energy_samples=len(e)-len(m.energy),
        discarded_frames=len(f)-len(m.frames),prior_files_unchanged=True,append=False,
        regenerated_velocities=False,recompiled=False,reseeded=False,physical_restart=False,
        start_x=r.cp.digest(state[0]),start_v=r.cp.digest(state[1]),start_box_nm=state[2].tolist())
    return m,receipt

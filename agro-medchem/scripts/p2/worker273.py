"""P2.7.3. Isolated serial rehearsal for 3ABV BCD. Only synthetic signals and read-only CPT tools."""
import argparse,sys,shutil,tempfile,json,math,copy
from pathlib import Path
import numpy as np
import readiness as r,signals273 as sim,watch273 as watch,receipt273 as cp,queue273 as worker
import prepare
from mw import require,read,save,sha,table
from p0 import claim
from poses import csvrows

NAMES=r.src.hand.NAMES
OPTS=('gpu_mode','gpu_id','threads','min_free_mib','cpt_min','pme','allow_cpu_fallback',
      'sample_ps','pause_ps','case','fault_member','limit')
FLAGS=dict(r.FLAGS,mode='SYNTHETIC',formal_tpr=False,gpu_runtime_verified=False,physical_completion=False,
           gaussian=False,energy_evaluated=False,kernels_launched=False)
LOCK=Path(tempfile.gettempdir())/'agro-medchem-p273-preview.lock'


def config(a):
    cfg=dict(watch.LIMITS)
    changed=set()
    for value in a.limit:
        k,sep,x=value.partition('=')
        require(sep and k in cfg and k not in changed and 0<float(x)<1e6,'Invalid or repeated limit '+k)
        cfg[k]=float(x)
        changed.add(k)
    return cfg


def sources(a):
    report=r.verify(a.ready)
    require(report['mode']=='SYNTHETIC' and report['may_prepare_production'] is False,
            'Only P2.7.2 preview archives can enter this rehearsal')
    prior=r.src.sealed(a.checked)
    audit=r.src.sealed(a.audit)
    plan=prior['plan']
    context=r.src.short.inputs(a)
    matches=[s for s in report['sources'] if s['sha256']==sha(a.checked/'manifest.json')]
    require(len(matches)==1 and prior['schema']==r.prod.SCHEMA and prior['mode']=='SYNTHETIC'
            and report['inputs']==context.hashes and all(plan['inputs'][k]==v for k,v in context.hashes.items())
            and audit['mode']=='SYNTHETIC' and audit['source']==plan['batch']
            and sha(a.audit/'manifest.json')==plan['audit'] and audit['route']==plan['route']
            and sha(a.ready/'atoms.csv')==sha(a.prepared/'charge-map.csv')
            and not any(prior[k] for k in ('mdrun','formal_tpr','permit_execution','queued','compiled_steps')),
            'Mismatched route, audit, zero-step production or upstream preparation')
    previous=matches[0]
    clock=plan['schedule']
    require(clock==previous['timing']==r.protocol.schedule(plan['protocol'],plan['terminal'],plan['options']),
            'Unverified production clock')
    r.src.hand.validate_seeds(plan['seeds'])
    hardware=a.hardware or a.ready
    if a.hardware:
        require(r.verify(hardware)['mode']=='PROBE','Use a sealed hardware probe')
    device=read(hardware/'device.json')
    require(device['gmx']['sha256']==read(a.ready/'device.json')['gmx']['sha256'],'Changed binary in probe')
    details=read(a.audit/'audit.json')
    jobs={}
    systems={}
    require([x['member'] for x in previous['rows']]==list(NAMES),'Incomplete or reordered job list')
    for row in previous['rows']:
        n=row['member']
        c=context.systems[n]
        folder=a.checked/n
        result=read(folder/'result.json')
        gate=read(folder/'upstream.json')
        require(gate==details['members'][n]['handoff'] and row['route']==plan['route'] and
                row['upstream']==result['upstream']==plan['members'][n]['upstream'] and
                result['status']==row['result']==prior['members'][n] and
                result['compiled']==(row['result']=='TEST_PASS')==(row['upstream']=='PASS'),
                'Wrong member or upstream decision')
        atoms=r.src.mapping(c,folder)
        require([row['H28_reference'],row['H29_reference']]==[int(x['reference_row']) for x in atoms[27:29]]
                and [row['H28'],row['H29'],row['C9']]==[int(atoms[i]['system_row']) for i in (27,28,8)],
                'Changed hydrogen crosswalk')
        job=dict(eligible=result['compiled'],upstream=row['upstream'],reasons=result['reasons'],
            hydrogen_rows=[row['H28_reference'],row['H29_reference']],atom_sha256=sha(folder/'atoms.csv'),
            member=n,origin=sha(folder/'upstream.json'),seeds=plan['seeds'][n])
        if job['eligible']:
            stage=details['members'][n]['stages'][plan['terminal']]
            stat=read(folder/'checks.json')
            require(stage['decision']['status']=='PASS' and stat['gen_vel']=='no' and not stat['nsteps']
             and stat['ld_seed']==job['seeds']['ld_seed'] and stat['compiled_x_sha256']==row['coordinate_digest']
             and stat['compiled_v_sha256']==row['velocity_digest'] and stat['ligand_charge_source']=='ZERO_PLACEHOLDER'
             and stat['ligand_mapping_sha256']==sha(a.ready/'atoms.csv') and stat['init_step']==clock['initial_step']
             and result['identity']==gate['endpoint']['identity'] and result['terminal_step']==stat['init_step']
             and stat['cip']=={ '13':n[0]} and stat['h_constraints']==len(c.hrows),
             'Invalid member origin, velocity, charge, mapping or clock')
            c=sim.start(c,folder)
            systems[n]=c
            job.update(identity=result['identity'],c9_sign=stat['c9_sign'],cip=n[0],tpr_dump=sha(folder/'dump.txt.gz'),
                       ld_seed=stat['ld_seed'],temperature_K=stat['temperature_K'],pressure_bar=plan['protocol']['common']['pressure_bar'],
                       volume_nm3=float(np.linalg.det(c.box/10)),mass_factor=c.mass_factor,
                       npt={k:stage['decision']['metrics'][k]['mean'] for k in watch.rules.THERM[:-1]})
        job['task']=cp.key([n,job,clock,plan['audit']])
        jobs[n]=job
    hashes=dict(checked=sha(a.checked/'manifest.json'),ready=sha(a.ready/'manifest.json'),
                hardware=sha(hardware/'manifest.json'),audit=sha(a.audit/'manifest.json'))
    return dict(route=plan['route'],hashes=hashes,jobs=jobs,clock=clock,device=device),systems


def schedule(a,src,systems):
    jobs=copy.deepcopy(src['jobs'])
    clock=src['clock']
    dt=clock['dt_ps']
    tick=r.src.pt.steps(sim.TICK_PS,dt)
    require(all(tick%clock['intervals_steps'][k]==0 for k in ('nstenergy','nstxout-compressed'))
            and clock['planned_steps']%tick==0,'Use energy and XTC intervals aligned to 50 ps ticks')
    span=r.src.pt.steps(a.sample_ps,dt) if a.sample_ps is not None else clock['planned_steps']
    require(span<=clock['planned_steps'] and span%tick==0,'Check sample span against production clock')
    if a.case not in (*sim.INTERRUPT,'normal'):
        minimum={'motion':400,'spike':200,'hot':1000,'density':1000,'stale-cpt':200*a.cpt_min+50}
        require(span*dt>=minimum.get(a.case,200),'Selected interval ends before the fault or first window')
    pause=None
    if a.case in sim.INTERRUPT:
        rel=r.src.pt.steps(a.pause_ps if a.pause_ps is not None else 2250,dt)
        require(rel%tick==0 and rel<span,'Pause must be on an earlier 50 ps boundary')
        pause=clock['initial_step']+rel
    else:
        require(a.pause_ps is None,'Use --pause-ps only for interruptions')
    require(a.case=='normal' or a.fault_member in systems,'Cannot inject a fault into a blocked member')
    for name,job in jobs.items():
        job['signal']=a.case if name==a.fault_member else 'normal'
    d=src['device']
    work=[(len(c.ref),clock['xtc_intervals']+1) for c in systems.values()]
    advice=r.gpu.plan(a,d,a.ready,work)
    del advice['free_bytes']
    active=advice['recommendation']=='GPU_CANDIDATE'
    dev=next((v for v in d['devices'] if v['device_key']==d['driver'].get('device_key')),None)
    require(active or a.case not in ('wrong-gpu','gpu-hot','low-vram','cuda'),'GPU fault needs a GPU candidate')
    resource=dict(advice,device_key=dev['device_key'] if active else None,gpu_id=a.gpu_id if active else None,
            gpu_name=dev['name'] if active else None,free_MiB=dev['free_MiB'] if active else None,
            pme='gpu' if active and a.pme=='gpu' else 'cpu',cpt_min=a.cpt_min,
            free_bytes=read(a.hardware/'resources.json' if a.hardware else a.ready/'resources.json')['free_bytes'],
            simulated_only=True)
    return dict(schema=worker.SCHEMA,mode='SYNTHETIC',route=src['route'],hashes=src['hashes'],jobs=jobs,
            gmx_sha256=d['gmx']['sha256'],clock=clock,stop_step=clock['initial_step']+span,pause_step=pause,
            tick_steps=tick,wall_seconds_per_tick=sim.WALL_S,limits=config(a),order=list(NAMES),
            options={k:getattr(a,k) for k in OPTS},resources=resource,parallelism=1,permit_execution=False)


def member_check(folder,n,job,s,plan):
    rows=csvrows(folder/'atoms.csv')
    refs=[int(r['reference_row']) for r in rows]
    require(len(rows)==42 and sorted(refs)==list(range(1,43)) and
        refs[27:29]==job['hydrogen_rows']==([28,29] if n=='R-Pyd' else [29,28]) and
        job['identity']['cip']=={'13':n[0]} and job['identity']['H28_H29_reference']==refs[27:29]
        and sum(r['element']=='H' for r in rows)==16,'Bad ligand permutation or hand')
    for i,row in enumerate(rows,1):
        require(row['molecule']==n and row['atom']==row['element']+str(i)
            and int(row['itp_row'])==int(row['member_row'])==i and
            int(row['system_row'])==int(row['dump_index'])+1==int(rows[0]['system_row'])+i-1 and
            not row['resp2_e'] and row['charge_source']=='ZERO_PLACEHOLDER','Ligand identity changed')
        if row['element']=='H':
            par=int(row['parent_row'])-1
            require(0<=par<len(rows) and rows[par]['element']!='H' and row['parent_system']==rows[par]['system_row']
                    and int(row['reference_parent'])==refs[par] and (i not in (28,29) or par==8),'Hydrogen parent')
    events=read(folder/'events.json')
    records=csvrows(folder/'progress.csv')
    require(records and [v['code'] for v in events]==s['events'] and int(records[-1]['step'])==s['observed_step']
            and float(records[-1]['percent'])==s['percent'] and records[-1]['status']==s['state'],
            'Changed event or progress records')
    res=plan['resources']
    for i,row in enumerate(records,1):
        require(int(row['attempt_step'])==s['start_step']+i*plan['tick_steps'] and
            int(row['part'])==s['part'] and int(row['heartbeat_s'])==i*plan['wall_seconds_per_tick'],
            'Bad heartbeat or progress clock')
        if row['status']!='HOLD':
            require(row['pme']==res['pme'] and row['gpu_id']==('' if res['gpu_id'] is None else str(res['gpu_id']))
                    and row['device_key']==(res['device_key'] or ''),'Unexpected GPU assignment')
    if s['recovery']:
        rec=read(folder/'recovery.json')
        require(rec==s['recovery'] and rec['checkpoint_step']==s['start_step'] and
            rec['target_step']==s['target_step']==rec['remaining_steps']+s['start_step'] and
            rec['rollback_steps']==rec['observed_step']-s['start_step'] and
            not any(rec[k] for k in ('recompiled','reseeded','regenerated_velocities','append','physical_restart')),
            'Bad segment boundary or changed initialization')


def verify(root):
    doc=r.src.sealed(root)
    require(doc['schema']==worker.SCHEMA and all(doc[k]==v for k,v in FLAGS.items())
            and not any(f.suffix.lower() in ('.tpr','.cpt','.xtc','.edr','.trr','.g96','.chk')
                        for f in root.rglob('*')),'Unsafe rehearsal archive')
    plan=read(root/'queue.json')
    require(plan==doc['plan'] and plan['parallelism']==1 and plan['order']==list(NAMES)
            and tuple(doc['members'])==NAMES and not plan['permit_execution'],'Wrong queue identity')
    resources=plan['resources']
    active=None
    stopped=False
    starts=[]
    for row in read(root/'transitions.json'):
        if row['state']=='RUNNING':
            require(active is None and not stopped and row['allocation']==resources and
                    resources['recommendation']!='HOLD','Overlapping, blocked or wrong allocation')
            active=row['member']
            starts.append(active)
        elif active:
            require(active==row['member'],'Interleaved worker transitions')
            if row['state'] in worker.DONE:
                active=None
                stopped=row['state'] in ('INTERRUPTED','HOLD')
    require(active is None and starts==sorted(set(starts)) and starts==doc['started'],'Incomplete serial trace')
    for n,s in doc['members'].items():
        job=plan['jobs'][n]
        require(job['task']==cp.key([n,{k:v for k,v in job.items() if k not in ('task','signal')},
                plan['clock'],plan['hashes']['audit']]),'Task identity mismatch')
        require(s==read(root/n/'result.json') and s['task']==job['task'] and
            not s['mdrun'] and not s['steps_executed'] and
            (s['state']=='BLOCKED')==(not job['eligible']),'Invalid result '+n)
        if 'part' in s:
            folder=root/n
            member_check(folder,n,job,s,plan)
            for name,field in [('energy','energy_count'),('frames','frame_count')]:
                stride=plan['clock']['intervals_steps']['nstenergy' if name=='energy' else 'nstxout-compressed']
                start=plan['clock']['initial_step']
                rows=cp.data(folder,name)
                count=0
                for count,v in enumerate(rows,1):
                    require(v['step']==start+count*stride and all(math.isfinite(value) for k,value in v.items() if k!='C13')
                            and abs(v['time_ps']-v['step']*plan['clock']['dt_ps'])<1e-6 and
                            abs(v['relative_ps']-count*stride*plan['clock']['dt_ps'])<1e-6,'Changed time series clock')
                    if name=='frames':
                        require(v['C13']==n[0] and [v['H28_reference'],v['H29_reference']]==job['hydrogen_rows']
                                and v['C9_volume6_A3']*job['c9_sign']>0,'Changed frame mapping')
                require(count==s[field] and start+count*stride==s['observed_step'],'Incomplete series')
            require(s['identity']==job['identity'] and s['target_step']==plan['clock']['target_step']
                and (s['state']=='TEST_COMPLETE')==(s['observed_step']==s['target_step'] and
                     'terminal' in s['witnesses']),'Invalid simulated endpoint')
            for kind,step in s['witnesses'].items():
                w=read(folder/(kind+'.json'))
                require(w['mode']=='SYNTHETIC' and not w['restartable'] and w['member']==n and
                        w['task']==job['task'] and w['identity']==job['identity'] and w['step']==step and
                        w['tpr']==job['tpr_dump'] and w['ld_seed']==job['ld_seed'] and w['part']==s['part']
                        and w['role']==kind,'Invalid checkpoint binding')
        else:
            require(set(p.name for p in (root/n).iterdir())=={'result.json'},'Unexpected work for held member')
    snapshot=worker.snapshot(root)
    require(snapshot['active_gpu'] is None and snapshot['states']=={n:s['state'] for n,s in doc['members'].items()}
            and not snapshot['queued'] and not snapshot['mdrun'],'Final worker snapshot differs')
    return doc


def process(a,root,plan,systems,tools,old=None):
    prior=None
    existing={}
    recovery={}
    if old:
        require(old['plan']==plan and old['status']=='INTERRUPTED' and not old['parent'],
                'Only an interrupted matching rehearsal can be resumed')
        prior=sha(a.paused/'manifest.json')
        for n,s in old['members'].items():
            if s['state']=='INTERRUPTED':
                recovery[n]=cp.restore(a.paused/n,plan,systems[n],s,tools,a.previous_cpt)
            elif s['state']!='QUEUED':
                existing[n]=s
        require(len(recovery)==1,'Missing unique stopped production task')
    root.mkdir()
    save(root/'queue.json',plan)
    q=worker.Queue(root,plan,existing)
    results={}
    halted=plan['resources']['recommendation']=='HOLD'
    try:
        for n,job in plan['jobs'].items():
            if n in existing:
                shutil.copytree(a.paused/n,root/n)
                results[n]=existing[n]
                continue
            if not job['eligible'] or halted:
                state='BLOCKED' if not job['eligible'] else 'QUEUED'
                (root/n).mkdir()
                s=dict(member=n,task=job['task'],state=state,reason=' | '.join(job['reasons']) or
                    (job['upstream'] if state=='BLOCKED' else 'WORKER_HOLD'),steps_executed=0,mdrun=False)
            else:
                print(n,job['signal'],'TEST WORKER',flush=True)
                s=worker.run_member(q,n,systems[n],tools,recovery.get(n))
                halted=s['state'] in ('HOLD','INTERRUPTED')
            results[n]=s
            print(n,s['state'],s['reason'],flush=True)
            save(root/n/'result.json',s)
    finally:
        q.db.close()
    states=[v['state'] for v in results.values()]
    status=next((x for x in ('INTERRUPTED','HOLD','FAILED','REVIEW') if x in states),None)
    status=status or ('HOLD' if halted else 'PARTIAL' if 'BLOCKED' in states else
                      'SAMPLED' if 'SAMPLED' in states else 'TEST_COMPLETE')
    save(root/'transitions.json',q.actions)
    keys=('member','state','reason','part','start_step','observed_step','target_step','percent','energy_count','frame_count')
    table(root/'summary.csv',[dict({k:s.get(k,'') for k in keys},steps_executed=0,events=' | '.join(s.get('events',[])))
                              for s in results.values()])
    require(not prior or (sha(a.paused/'manifest.json')==prior and r.src.sealed(a.paused)==old),'Changed parent')
    for k,p in [('ready',a.ready),('hardware',a.hardware or a.ready),('audit',a.audit),('checked',a.checked)]:
        require(sha(p/'manifest.json')==plan['hashes'][k] and r.src.sealed(p),'Source changed during test')
    return r.minimize.publish(root,dict(schema=worker.SCHEMA,plan=plan,members=results,status=status,parent=prior,
            started=[x['member'] for x in q.actions if x['state']=='RUNNING'],**FLAGS))


def parser():
    cli=argparse.ArgumentParser(description=__doc__,allow_abbrev=False)
    sub=cli.add_subparsers(dest='action',required=True)
    for verb in ('plan','preview','resume','verify','status'):
        p=sub.add_parser(verb,allow_abbrev=False)
        if verb in ('verify','status'):
            p.add_argument('--check',required=True,type=Path)
            continue
        for k in (*r.src.short.INPUTS,'ready','checked','audit','hardware'):
            p.add_argument('--'+k,required=k!='hardware',type=Path,action=r.prod.Once)
        if verb!='plan':
            p.add_argument('--out',type=Path,required=True,action=r.prod.Once)
        p.add_argument('--gmx')
        p.add_argument('--gmxlib',type=Path)
        p.set_defaults(maxh=None)
        if verb=='resume':
            p.add_argument('--paused',type=Path,required=True)
            p.add_argument('--previous-cpt',action='store_true')
            continue
        p.add_argument('--gpu-mode',choices=('gpu-preferred','gpu-required','cpu'),default='gpu-preferred')
        p.add_argument('--allow-cpu-fallback',action='store_true')
        p.add_argument('--pme',choices=('auto','cpu','gpu'),default='auto')
        p.add_argument('--case',choices=sim.CASES,default='normal')
        p.add_argument('--fault-member',choices=NAMES,default=NAMES[0])
        p.add_argument('--limit',action='append',default=[])
        for k,d in [('threads',None),('cpt-min',10),('min-free-mib',2048),('gpu-id',0),
                    ('sample-ps',None),('pause-ps',None)]:
            p.add_argument('--'+k,type=int,default=d)
    return cli


def run(a):
    if a.action in ('status','verify'):
        if a.action=='status' and not (a.check/'manifest.sha256').exists():
            print(json.dumps(worker.snapshot(a.check),indent=2))
            return 2
        doc=verify(a.check)
        print(json.dumps(dict(status=doc['status'],members=doc['members'],resources=doc['plan']['resources'],
                             steps_executed=0,synthetic=True),indent=2))
        return 0
    old=None
    if a.action=='resume':
        old=verify(a.paused)
        require(set(old['plan']['options'])==set(OPTS),'Wrong options in interrupted archive')
        for k,v in old['plan']['options'].items():
            setattr(a,k,v)
    if a.action!='plan':
        require(not a.out.exists() and not a.out.is_symlink() and all(
            not isinstance(p,Path) or p.resolve() not in a.out.resolve().parents for k,p in vars(a).items() if k!='out'),
            'Use a fresh output outside inputs')
    src,systems=sources(a)
    plan=schedule(a,src,systems)
    if a.action=='plan':
        print(json.dumps(plan,indent=2))
        return 2 if plan['resources']['recommendation']=='HOLD' else 0
    tools=prepare.tools(a)
    require(sha(Path(tools[0]))==plan['gmx_sha256'],'Probe this local GROMACS executable first')
    a.out.parent.mkdir(parents=True,exist_ok=True)
    with claim(LOCK) as acquired:
        require(acquired,'Another rehearsal worker is active')
        doc=process(a,a.out,plan,systems,tools,old)
        require(verify(a.out)==doc,'Publication check failed')
    print('P2.7.3',doc['status'],'SYNTHETIC | 0 steps | no real queue or GPU work')
    return 0 if doc['status'] in ('TEST_COMPLETE','SAMPLED') else 2


if __name__=='__main__':
    try:
        sys.exit(run(parser().parse_args()))
    except Exception as ex:
        sys.exit('P2.7.3 REVIEW: '+str(ex))

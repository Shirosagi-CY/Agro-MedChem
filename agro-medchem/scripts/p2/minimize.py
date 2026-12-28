"""3ABV mode B staged minimization. Preview is strictly synthetic. Only run can execute."""
from pathlib import Path
from argparse import ArgumentParser,Namespace
import sys,gzip,os,math,tempfile
import prepare,frame253 as fr,log253,fixture253 as fx
from mw import require,save,read,sha,Review
from poses import load_poses
from p0 import claim,STATE

emit=prepare.em.preview.emit
STAGES=('EM1','EM2','EM3')
SCHEMA='agro-3abv-em-253-v1'


def inventory(root):
    return {f.relative_to(root).as_posix():sha(f) for f in sorted(root.rglob('*')) if f.is_file()
            and f.relative_to(root).as_posix() not in ('manifest.json','manifest.sha256','.worker.lock')}


def verify_files(root):
    doc=read(root/'manifest.json')
    require(sha(root/'manifest.json')==(root/'manifest.sha256').read_text().strip()
            and doc['files']==inventory(root),'Changed or incomplete evidence in '+str(root))
    return doc


def publish(root,report):
    report=dict(report,files=inventory(root))
    with tempfile.TemporaryDirectory(dir=str(root.parent),prefix='stamp253_') as wd:
        tmp=Path(wd)
        save(tmp/'manifest.json',report)
        save(tmp/'manifest.sha256',sha(tmp/'manifest.json')+'\n')
        for key in ('manifest.json','manifest.sha256'):
            os.replace(tmp/key,root/key)
    return report


def sources(a,formal):
    mode='prepare' if formal else 'preview'
    require(read(a.prepared/'manifest.json')['mode']==mode,'Wrong P2.5.2 mode. Preview and benchmark cannot run.')
    if formal:
        prepare.source_check(a,True)
    args=Namespace(**dict(vars(a),action='verify',check=a.prepared))
    doc=prepare.archive(args,a.prepared,mode,True)
    if formal:
        import engine253
        engine253.eligible(doc)
    return doc


def plan(a,doc,formal,case):
    cfg=prepare.em.pt.validate(read(a.stages/'protocol.json'))
    names=list(doc['members'])
    require(names==['R-Pyd','S-Pyd'],'Expected this two-member Pyd task in verified order')
    require(0<a.warn<a.pause and math.isfinite(a.pause),'Require 0 < warn < pause in angstroms')
    require(case in fx.CASES and (not formal or case=='success'),'Preview fixtures cannot run')
    steps=read(a.stages/'manifest.json')['members']
    restraint={n:{s:steps[n]['stages'][s]['static']['counts'] for s in STAGES} for n in names}
    return dict(schema=SCHEMA,mode='FORMAL' if formal else 'SYNTHETIC',fixture=None if formal else case,
                system='3ABV B/C/D',order=names,protocol=cfg,restraints=restraint,charge_status=doc['charge_status'],
                blockers=doc['blockers'],prepared_sha256=sha(a.prepared/'manifest.json'),
                stages_sha256=doc['stages_sha256'],warn_A=a.warn,pause_A=a.pause)


def analyze(folder,c,prior,stage,plan,verify):
    simulated=plan['mode']=='SYNTHETIC'
    test=plan['fixture'] if c.name=='R-Pyd' and stage=='EM2' else 'success'
    cfg=plan['protocol'][stage]
    console=(folder/'console.log').read_bytes().decode('utf8',errors='replace')
    log=(folder/'em.log').read_text('utf8',errors='replace')
    if simulated:
        xyz=gzip.decompress((folder/'end.g96.gz').read_bytes()).decode('ascii')
        require((console,log,xyz)==fx.example(c,prior,stage,cfg,test),'Synthetic source mismatch')
    else:
        xyz=(folder/'end.g96').read_text('ascii')
        require('SYNTHETIC' not in log+console and 'SYNTHETIC' not in xyz[:200],'Preview data in formal batch')
    stat=dict(log=None,frame=None,peak=None,reasons=[])
    try:
        result,rows,terms=log253.analyze(console,log,read(folder/'exit.json')['code'],cfg,len(c.ref))
        if not simulated:
            import engine253
            engine253.check_edr(folder,rows,result)
        ids=fr.locate(c,{r['system_row'] for r in rows})
        atom=ids[result['atom']]
        stat.update(log=result,peak=atom)
        stat['reasons']+=result['warnings']
        emit(folder,'trials.csv',rows,verify)
        emit(folder,'terms.csv',terms,verify)
        emit(folder,'force-atoms.csv',[dict(step=r['step'],accepted=r['accepted'],fmax=r['fmax'],
             **ids[r['system_row']]) for r in rows],verify)
    except (Review,ValueError,IndexError,OverflowError) as exc:
        stat['reasons'].append('LOG: '+str(exc))
    x=None
    try:
        x,frame,detail=fr.assess(c,fr.g96(xyz,c),prior,plan['warn_A'],plan['pause_A'])
        stat['frame']=frame
        for key,values in detail.items():
            emit(folder,key,values,verify)
        if not frame['geometry_ok']:
            stat['reasons'].append('STRUCTURE_REVIEW')
        if frame['level']=='PAUSE':
            stat['reasons'].append('RMSD_REVIEW')
    except (Review,ValueError,IndexError) as exc:
        stat['reasons'].append('FRAME: '+str(exc))
    return stat,x


def attempt(a,root,c,stage,prior,source,folder,plan,tools,verify):
    synthetic=plan['mode']=='SYNTHETIC'
    cfg=plan['protocol'][stage]
    counts=plan['restraints'][c.name][stage]
    binding=dict(mode=plan['mode'],molecule=c.name,stage=stage,plan_sha256=sha(root/'queue.json'),
                 input_sha256=sha(source),reference_sha256=sha(c.folder/'system.gro') if sum(counts.values()) else None,
                 restraint_counts=counts,parameters=cfg)
    if verify:
        old=verify_files(folder)
        require(old['binding']==binding,'Wrong endpoint, stage or member')
        if old.get('execution_error'):
            require(not synthetic and not old['passed'],'Invalid execution failure')
            return old,None
    emit(folder,'input.json',binding,verify)
    if synthetic:
        if not verify:
            case=plan['fixture'] if c.name=='R-Pyd' and stage=='EM2' else 'success'
            fx.emit(folder,fx.example(c,prior,stage,cfg,case))
            save(folder/'exit.json',dict(code=0,synthetic=True))
    else:
        import engine253
        try:
            engine253.input_tpr(a,c,stage,source,folder,plan['protocol'],tools,verify)
            if not verify:
                require(sha(source)==binding['input_sha256'] and
                        sha(a.prepared/'manifest.json')==plan['prepared_sha256'] and
                        read(a.prepared/'manifest.json')['files']==inventory(a.prepared) and
                        sha(a.stages/'manifest.json')==plan['stages_sha256'] and
                        read(a.stages/'manifest.json')['files']==inventory(a.stages),'Inputs changed before launch')
                engine253.execute(a,folder,tools,root)
                require(all((folder/f).is_file() and (folder/f).stat().st_size for f in
                        ('end.g96','em.log','console.log','em.edr','potential.xvg')),'Missing engine output')
        except Exception as exc:
            if verify or (STATE/'p253-active.json').exists():
                raise
            return publish(folder,dict(binding=binding,passed=False,reasons=[str(exc)],
                          execution_error=True,log=None,frame=None,peak=None)),None
    try:
        result,x=analyze(folder,c,prior,stage,plan,verify)
    except (UnicodeError,OSError) as exc:
        if verify or synthetic:
            raise
        return publish(folder,dict(binding=binding,passed=False,reasons=[str(exc)],
                       execution_error=True,log=None,frame=None,peak=None)),None
    result.update(binding=binding,passed=not result['reasons'])
    if verify:
        require(dict(result,files=old['files'])==old,'Analysis replay mismatch')
        return old,x
    return publish(folder,result),x


def brief(name,stage,status,record=None):
    row=dict(molecule=name,stage=stage,status=status)
    record=record or {}
    for group,keys in [('log','reason evaluations rejected initial_kJ_mol final_kJ_mol delta_kJ_mol fmax tolerance force_norm'),
                       ('peak','system_row local_row site parent_system reference_row'),
                       ('frame','rmsd_A stage_rmsd_A level close_pairs cross_HH geometry_ok')]:
        for k in keys.split():
            row[k]=(record.get(group) or {}).get(k,'')
    row['reasons']=' | '.join(record.get('reasons',[]))
    return row


def process(a,root,plan,poses,tools,verify=False):
    synthetic=plan['mode']=='SYNTHETIC'
    events=[]
    summary=[]
    members={}
    count=0
    paused=False
    for name in plan['order']:
        c=fr.System(a,poses[name])
        prior=c.ref
        source=c.folder/'system.gro'
        expected_source=read(a.prepared/'manifest.json')['files'][name+'/system.gro']
        failed=False
        for stage in STAGES:
            parent=root/name/stage
            runs=sorted(parent.iterdir()) if parent.exists() else []
            require(all(f.is_dir() and f.name==f'{i:04}' for i,f in enumerate(runs,1)),'Invalid attempt order')
            if failed or paused:
                require(not runs,'Found work past a dependency boundary')
                summary.append(brief(name,stage,'BLOCKED' if failed else 'PENDING'))
                continue
            require(sha(source)==expected_source,'Predecessor changed after acceptance')
            latest=None
            for folder in runs:
                require(not latest or not latest['passed'],'Duplicate completed stage')
                if not (folder/'manifest.sha256').exists():
                    events.append(dict(path=folder.relative_to(root).as_posix(),status='INTERRUPTED'))
                    latest=None
                    continue
                latest,x=attempt(a,root,c,stage,prior,source,folder,plan,tools,True)
                events.append(dict(path=folder.relative_to(root).as_posix(),status='PASS' if latest['passed'] else 'REVIEW'))
            if not latest or (not latest['passed'] and a.retry and not verify):
                if verify:
                    require(not runs,'Unfinished attempt. Resume before verify')
                    paused=True
                    summary.append(brief(name,stage,'PENDING'))
                    continue
                if a.stop_after and count>=a.stop_after:
                    paused=True
                    summary.append(brief(name,stage,'PENDING'))
                    continue
                folder=parent/f'{len(runs)+1:04}'
                folder.mkdir(parents=True)
                latest,x=attempt(a,root,c,stage,prior,source,folder,plan,tools,False)
                count+=1
                events.append(dict(path=folder.relative_to(root).as_posix(),status='PASS' if latest['passed'] else 'REVIEW'))
            failed=not latest['passed']
            status=('TEST_PASS' if synthetic else 'ACCEPTED') if not failed else 'REVIEW'
            summary.append(brief(name,stage,status,latest))
            print(plan['mode'],name,stage,status,*latest['reasons'],flush=True)
            if not failed:
                require(x is not None,'Accepted stage without endpoint')
                prior=x
                source=folder/('end.g96.gz' if synthetic else 'end.g96')
                expected_source=latest['files'][source.name]
                require(sha(source)==expected_source,'Accepted output changed')
        complete=not failed and not paused
        restrained=bool(sum(plan['restraints'][name]['EM3'].values()))
        members[name]=dict(state='REVIEW' if failed else 'PENDING' if paused else 'TEST_PASS' if synthetic else 'ACCEPTED',
            final_restrained=restrained,physical_convergence=complete and not synthetic,
            may_prepare_equilibration=complete and not (synthetic or restrained),
            accepted_endpoint=source.relative_to(root).as_posix() if complete and not synthetic else None)
    require(sha(a.prepared/'manifest.json')==plan['prepared_sha256'] and
        inventory(a.prepared)==read(a.prepared/'manifest.json')['files'],'P2.5.2 changed during analysis')
    if synthetic:
        require(not any(f.suffix.lower() in ('.tpr','.edr','.xtc','.trr','.chk','.cpt','.g96') for f in root.rglob('*')),
                'Real engine artifacts in synthetic batch')
    if verify:
        emit(root,'summary.csv',summary,True)
    else:
        with tempfile.TemporaryDirectory(dir=str(root.parent),prefix='csv253_') as tmp:
            emit(Path(tmp),'summary.csv',summary,False)
            os.replace(Path(tmp)/'summary.csv',root/'summary.csv')
    engine_steps=None
    evaluated=None
    if not synthetic:
        records=[read(root/e['path']/'manifest.json') for e in events if e['status']!='INTERRUPTED']
        if len(records)==len(events) and all(r.get('log') for r in records):
            engine_steps=sum(r['log']['evaluations']-1 for r in records)
            evaluated=bool(records)
    report=dict(schema=SCHEMA,mode=plan['mode'],plan=plan,members=members,events=events,
                gaussian=False,md=False,md_ready=False,queued_real=False,energy_evaluated=False if synthetic else evaluated,
                mdrun=False if synthetic else any(root.rglob('command.json')),
                steps_executed=0 if synthetic else engine_steps,paused=paused,
                status='REVIEW' if any(m['state']=='REVIEW' for m in members.values()) else 'PAUSED' if paused
                else 'SYNTHETIC_PASS' if synthetic else 'ACCEPTED')
    if verify:
        old=verify_files(root)
        require(dict(report,files=old['files'])==old,'Queue replay mismatch')
        return old
    return publish(root,report)


def run(a):
    verify=a.action=='verify'
    formal=a.action=='run' or (verify and bool(a.review))
    root=a.out.resolve()
    require(not a.out.is_symlink() and (not root.exists() if not (verify or a.resume) else root.is_dir()),
            'Use a fresh --out or explicitly resume/verify an existing batch')
    for k,p in vars(a).items():
        if k!='out' and isinstance(p,Path):
            path=(p.parent if k=='job' else p).resolve()
            require(root!=path and path not in root.parents and root not in path.parents,'Output overlaps input')
    require(not a.retry or a.resume,'Use --resume with --retry')
    require(0<=a.stop_after<=6 and a.threads>0,'Check stop and thread settings')
    require(0<a.warn<a.pause and math.isfinite(a.pause),'Require 0 < warn < pause in angstroms')
    if a.action=='run':
        require(a.execute and a.review and a.analysis,'Real execution needs explicit --execute and reviewed RESP2')
    if verify or a.resume:
        require(not any(f.is_symlink() for f in root.rglob('*')),'Linked output not supported')
        if verify:
            verify_files(root)
        stored=read(root/'queue.json')['fixture'] or 'success'
        require(a.case is None or a.case==stored,'Cannot change a fixture on resume')
        a.case=stored
    elif a.case is None:
        a.case='success'
    doc=sources(a,formal)
    batch=plan(a,doc,formal,a.case)
    poses,_=load_poses(a.job)
    tools=prepare.tools(a) if formal else None
    if verify:
        emit(root,'queue.json',batch,True)
        return process(a,root,batch,poses,tools,True)
    if not a.resume:
        root.mkdir(parents=True)
    with claim(STATE/'md-worker.lock' if formal else root/'.worker.lock') as acquired:
        require(acquired,'Another worker is active')
        emit(root,'queue.json',batch,a.resume)
        if a.resume and (root/'manifest.sha256').exists():
            verify_files(root)
        if formal:
            import engine253
            engine253.queue_clear(root,a.resume,a.confirmed_stopped)
        if a.resume and (root/'manifest.sha256').exists() and not a.retry and not read(root/'manifest.json')['paused']:
            return process(a,root,batch,poses,tools,True)
        if a.resume:
            # Invalidate the old completion stamp before starting a new attempt.
            for file in ('manifest.sha256','manifest.json'):
                if (root/file).is_file():
                    (root/file).unlink()
        return process(a,root,batch,poses,tools)


def parser():
    cli=ArgumentParser(description=__doc__,allow_abbrev=False)
    sub=cli.add_subparsers(dest='action',required=True)
    for action in ('preview','verify','run'):
        p=sub.add_parser(action,allow_abbrev=False)
        p.set_defaults(resume=False,case=None,threads=1,retry=False,stop_after=0,review=None)
        for k in ('pdb','job','draft','probe','dry','wet','audit','repaired','stages','prepared','out'):
            p.add_argument('--'+k,type=Path,required=True)
        p.add_argument('--from',dest='previous',type=Path,required=True)
        p.add_argument('--gmx')
        for k in ('analysis','amber-home','charged','gmxlib'):
            p.add_argument('--'+k,type=Path,required=k=='analysis' and action=='run')
        p.add_argument('--warn',type=float,default=1.,help='Pocket-aligned heavy RMSD warning (angstrom)')
        p.add_argument('--pause',type=float,default=2.,help='Pocket-aligned heavy RMSD hold (angstrom)')
        if action!='preview':
            p.add_argument('--review',type=Path,required=action=='run')
        if action!='verify':
            p.add_argument('--resume',action='store_true')
            p.add_argument('--retry',action='store_true',help='Repeat a failed stage in a fresh attempt')
        if action=='preview':
            p.add_argument('--case',choices=fx.CASES,default=None,help='Fault injected only at R-Pyd EM2')
            p.add_argument('--stop-after',type=int,default=0,help='Pause after this many new stage attempts')
        if action=='run':
            p.add_argument('--execute',action='store_true',required=True)
            p.add_argument('--confirmed-stopped',action='store_true')
            p.add_argument('--threads',type=int,default=1)
    return cli


if __name__=='__main__':
    try:
        args=parser().parse_args()
        report=run(args)
        print('P2.5.3',args.action,report['status'],report['plan']['charge_status'],
              'NO PHYSICAL CALCULATION' if report['mode']=='SYNTHETIC' else 'NO MD')
        sys.exit(2 if report['status']=='REVIEW' else 0)
    except Exception as exc:
        sys.exit('P2.5.3 REVIEW: '+str(exc))

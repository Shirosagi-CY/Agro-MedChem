"""P2.6.3 synthetic equilibration queue, analysis and replay. No engine or production commands."""
from argparse import ArgumentParser
from pathlib import Path
import sys,json,shutil
import states,minimize,protocol261 as pt,relay263 as relay,series263 as stream,rules263 as rules,watch263 as watch
from mw import require,read,save,sha,scratch

SCHEMA='agro-3abv-eq-monitor-1'
DEFAULT_KEYS=['B:173','C:46','D:91']


def plan(ctx,a):
    require(0<a.fixture_seed<2147483647,'Invalid test-stream seed')
    return dict(schema=SCHEMA,mode='SYNTHETIC',system='3ABV B/C/D',members=list(relay.NAMES),parallelism=1,
        stages=list(pt.PHASES),case=a.case,target=a.target,fixture_seed=a.fixture_seed,thresholds=rules.limits(a.overrides),
        residues=a.key or DEFAULT_KEYS,inputs=ctx.hashes,protocol=ctx.cfg,seeds=ctx.states['seeds'],
        blockers=ctx.states['blockers'],automatic_extensions=False,**watch.FLAGS)


def check_plan(ctx,p):
    require(p['schema']==SCHEMA and p['mode']=='SYNTHETIC' and p['inputs']==ctx.hashes and
            p['target'] in relay.NAMES and p['case'] in stream.CASES and set(p['thresholds'])==set(rules.LIMITS),
            'Wrong batch, mode or protocol')
    from types import SimpleNamespace
    a=SimpleNamespace(case=p['case'],target=p['target'],fixture_seed=p['fixture_seed'],
        key=p['residues'],overrides=[k+'='+str(v) for k,v in p['thresholds'].items()])
    require(p==plan(ctx,a),'Queue policy changed')


def snapshot(ctx,p,root):
    save(root/'queue.json',p)
    save(root/'bindings.json',ctx.bindings)
    for key in ('hydrogens.csv','ligand-map.csv'):
        shutil.copyfile(ctx.a.states/key,root/key)
    shutil.copyfile(ctx.a.stages/'alignment.ndx',root/'alignment.ndx')
    save(root/'reference.json',{name:dict(mass_Da=c.mass_da,atom_count=len(c.ref),fit_atoms=len(c.fit),
        key_residues=list(c.keys),pose_id=c.p['pose_id'],test_start='REPAIRED',physical_EM3=False,
        raw_pose_sha256=sha(c.p['source']/'pose.sdf'),original_dock_preserved=True,
        charge_source=c.rows[0]['charge_source'],watched_oxygen_count=len(c.probes)) for name,c in ctx.systems.items()})


def row(name,stage,result,run):
    values=result.get('metrics',{})
    def mean(k):
        return values.get(k,{}).get('mean','')
    return dict(member=name,phase=stage,status=result['status'],synthetic=True,
        last_step=run.get('last_step',''),energy_rows=run.get('energy_samples',0),
        frames=run.get('coordinate_samples',0),pcoupl=run.get('pcoupl',''),
        window_start_ps=result.get('window_start_ps',''),window_end_ps=result.get('window_end_ps',''),
        **{k:mean(k) for k in rules.THERM+rules.GEOM},
        pressure_se_bar=max((v['se'] for v in result.get('pressure',{}).values()),default=''),
        effective_blocks_min=min((v['effective'] for v in result.get('pressure',{}).values()),default=''),
        peak_ligand_A=result.get('peak_rmsd_A',''),suggest_ps=result.get('suggest_ps',0),
        warnings=' | '.join(result.get('warnings',[])),reasons=' | '.join(result.get('reasons',[])),steps_executed=0)


def batch(ctx,p,root,paused=None,quiet=False):
    check_plan(ctx,p)
    lineage=None
    if paused:
        prior=minimize.verify_files(paused)
        require(prior['status']=='INTERRUPTED' and prior['queue']==p and not prior['resumed_from']
            and p['case']=='interrupt','Only a verified stopped attempt can resume')
        lineage=sha(paused/'manifest.json')
    root.mkdir()
    snapshot(ctx,p,root)
    events=[]
    rows=[]
    members={}
    stopped=False
    resumed=0
    def event(action,**info):
        events.append(dict(seq=len(events)+1,member=name,phase=phase,event=action,**info))
    for name in relay.NAMES:
        state='PENDING' if stopped else 'PASS'
        previous=None
        for phase in pt.PHASES:
            if stopped or state!='PASS':
                rows.append(row(name,phase,dict(status='PENDING' if stopped else 'BLOCKED'),{}))
                continue
            folder=root/name/phase
            old=paused/name/phase if paused else None
            source=None
            if old and old.exists():
                archived=read(old/'run.json')
                if archived['status']=='INTERRUPTED':
                    require(phase=='NPT3' and name==p['target'] and not resumed,'Unexpected interruption')
                    source=old
                    resumed+=1
                else:
                    require(archived['status']=='PASS','Cannot reuse unaccepted predecessor')
                    event('REUSE',verified_source=sha(old/'run.json'))
                    shutil.copytree(old,folder)
            if not folder.exists():
                event('RESUME' if source else 'START',previous=previous)
                result=watch.phase_run(ctx,p,ctx.systems[name],phase,root,source)
            else:
                result=read(folder/'decision.json')
            receipt=read(folder/'run.json')
            state=result['status']
            require(receipt['status']==state and receipt['binding']==ctx.bindings[name][phase]
                and receipt['member']==name and receipt['phase']==phase,'Stage receipt mismatch')
            previous=sha(folder/'run.json')
            rows.append(row(name,phase,result,receipt))
            event(state,last_step=receipt['last_step'],reasons=result['reasons'],receipt=previous)
            if not quiet:
                print(name,phase,state,receipt['last_step'],' '.join(result['reasons']),flush=True)
            if state=='INTERRUPTED':
                stopped=True
        members[name]=state
    require(resumed==int(bool(paused)),'Missing resume target')
    if paused:
        require(minimize.verify_files(paused)==prior and sha(paused/'manifest.json')==lineage,'Pause archive changed')
    require(relay.attest(ctx.a)==ctx.hashes,'Source changed during preview')
    status=next((x for x in ('INTERRUPTED','FAILED','REVIEW','EXTEND') if x in members.values()),'TEST_PASS')
    watch.table(root,'summary.csv',rows)
    save(root/'events.json',events)
    watch.publish(root,status,members=members)
    return minimize.publish(root,dict(schema=SCHEMA,mode='SYNTHETIC',status=status,queue=p,members=members,
        resumed_from=lineage,synthetic_resumes=resumed,**watch.FLAGS))


def replay(ctx,folder,paused=None):
    require(folder.is_dir() and not folder.is_symlink() and not any(p.is_symlink() for p in folder.rglob('*')),
            'A complete unlinked preview is required')
    stored=minimize.verify_files(folder)
    require(stored['schema']==SCHEMA and stored['mode']=='SYNTHETIC'
        and bool(stored['resumed_from'])==bool(paused),'Match --paused to recovery lineage')
    p=read(folder/'queue.json')
    require(p==stored['queue'],'Queue record mismatch')
    if paused:
        require(stored['resumed_from']==sha(paused/'manifest.json'),'Wrong stopped batch')
        replay(ctx,paused)
    with scratch('replay263_') as temp:
        other=batch(ctx,p,temp/'copy',paused,True)
        require(stored==other,'Regenerated data, decisions or recovered state differ')
    return stored


def parser():
    cli=ArgumentParser(description=__doc__,allow_abbrev=False)
    sub=cli.add_subparsers(required=True,dest='action')
    for action in ('plan','preview','resume','verify','status'):
        p=sub.add_parser(action,allow_abbrev=False)
        if action in ('verify','status'):
            p.add_argument('--check',type=Path,required=True)
        if action=='status':
            continue
        for field in relay.INPUTS:
            p.add_argument('--'+field,type=Path,required=True)
        if action in ('preview','resume'):
            p.add_argument('--out',type=Path,required=True)
        if action in ('resume','verify'):
            p.add_argument('--paused',type=Path,required=action=='resume')
        else:
            p.add_argument('--case',choices=list(stream.CASES),default='normal')
            p.add_argument('--target',choices=relay.NAMES,default=relay.NAMES[0])
            p.add_argument('--fixture-seed',type=int,default=263)
            p.add_argument('--set',dest='overrides',default=[],action='append')
            p.add_argument('--key',default=[],action='append')
    return cli


def run(a):
    if a.action=='status':
        if (a.check/'manifest.json').is_file():
            stored=minimize.verify_files(a.check)
            require(stored['schema']==SCHEMA,'Not a P2.6.3 batch')
        info=read(a.check/'progress.json')
        require(info['synthetic'] is True and not info['mdrun'],'Not a synthetic monitor')
        print(json.dumps(dict(info,sealed=(a.check/'manifest.json').is_file()),indent=2))
        return 0
    if a.action in ('preview','resume'):
        out=a.out.resolve()
        require(not out.exists() and not a.out.is_symlink(),'Use a new output directory')
        for k,f in vars(a).items():
            if k!='out' and isinstance(f,Path):
                d=(f.parent if k=='job' else f).resolve()
                require(d!=out and d not in out.parents and out not in d.parents,'Input/output overlap')
    if a.action in ('verify','resume'):
        params=read((a.check if a.action=='verify' else a.paused)/'queue.json')
        keys=params['residues']
    else:
        keys=a.key or DEFAULT_KEYS
    require(keys and len(keys)==len(set(keys)),'Expected unique residue selectors')
    ctx=relay.inputs(a,keys)
    if a.action=='verify':
        summary=replay(ctx,a.check,a.paused)
    else:
        if a.action=='resume':
            replay(ctx,a.paused)
            p=params
        else:
            p=plan(ctx,a)
        if a.action=='plan':
            print(json.dumps(dict(p,bindings=ctx.bindings,limits=rules.WINDOWS),indent=2))
            return 0
        out.parent.mkdir(exist_ok=True,parents=True)
        summary=batch(ctx,p,out,getattr(a,'paused',None))
    print('P2.6.3',a.action,summary['status'],summary['members'],'SYNTHETIC ONLY, ZERO STEPS')
    return int(a.action!='verify' and summary['status'] not in ('TEST_PASS','INTERRUPTED'))


if __name__=='__main__':
    try:
        sys.exit(run(parser().parse_args()))
    except Exception as exc:
        sys.exit('P2.6.3 REVIEW: '+str(exc))

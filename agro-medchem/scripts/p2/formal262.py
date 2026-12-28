"""Explicit formal input preparation and read-only checkpoint checks. Never starts mdrun."""
from argparse import Namespace
import shutil,copy
import numpy as np
import minimize,states,prepare,protocol261 as pt,checkpoint262 as cp,handoff262 as hand,build262 as build
import static243 as ev
from mw import require,read,save,sha,scratch
from poses import load_poses


def origin(a):
    meta=read(a.prepared/'manifest.json')
    require(meta['mode']=='prepare' and meta['formal_topology'] and meta['em1_prepared']
            and not meta['blockers'],'Requires reviewed formal P2.5.2 inputs, not a preview or benchmark')
    plan=read(a.em/'queue.json')
    require(plan['mode']=='FORMAL' and plan['fixture'] is None,'Synthetic EM cannot feed NVT')
    args=Namespace(**{k:getattr(a,k) for k in states.FIELDS},action='verify',out=a.em,
                   case=None,resume=False,retry=False,threads=1,stop_after=0,
                   warn=plan['warn_A'],pause=plan['pause_A'])
    batch=minimize.run(args)
    return hand.approved_endpoint(batch,a.em,a.prepared,a.member)


def binding(a,end):
    return dict(member=a.member,em_manifest=sha(a.em/'manifest.json'),em3_sha256=sha(end),
                prepared_manifest=sha(a.prepared/'manifest.json'),review_sha256=sha(a.review),
                charge_map=sha(a.prepared/'charge-map.csv'))


def receipt(a,record,kind):
    src=a.run_dir
    f=src/('eq_prev.cpt' if getattr(a,'previous_cpt',False) else 'eq.cpt')
    cp.inspect_binary(f)
    require(not src.is_symlink() and not (src/'input.tpr').is_symlink() and
            sha(src/'input.tpr')==record['tpr_sha256']==sha(a.from_state/'input.tpr'),
            'Run TPR and approved stage differ')
    require(not (src/'run.json').is_symlink() and kind in ('resume','handoff'),'Invalid run receipt')
    ticket=read(src/'run.json')
    require(ticket['schema']=='agro-3abv-eq-run-1' and ticket['mode']=='FORMAL' and
            ticket['stage_manifest']==sha(a.from_state/'manifest.json') and ticket['member']==a.member and
            ticket['phase']==record['phase'] and ticket['tpr_sha256']==record['tpr_sha256'] and
            ticket['checkpoints'][f.name]==sha(f),'Checkpoint not bound to this approved run')
    require((ticket['status']=='ACCEPTED' if kind=='handoff' else
             ticket['status']=='INTERRUPTED' and ticket['worker_stopped'] is True),
             'A stage handoff needs acceptance, recovery needs a stopped attempt')
    return f,ticket


def labeled_endpoint(raw,c,state):
    # G96 stores nine decimals. The default dump prints only six significant
    # digits. Check agreement before using the G96 box for reference scaling.
    from frame253 import g96
    require('SYNTHETIC' not in raw and 'PREVIEW' not in raw,'Nonphysical stage endpoint')
    values=np.array(raw.splitlines()[-2].split(),float)
    require(values.shape==(9,),'Expected full triclinic box')
    cell=values[[0,3,4,5,1,6,7,8,2]].reshape(3,3)
    cp.compare(cell,state[2],'checkpoint and labeled endpoint box')
    local=copy.copy(c)
    local.box=cell*10
    x=g96(raw,local)/10
    cp.compare(x,state[0],'checkpoint and labeled endpoint')
    return x,state[1],cell


def load_checkpoint(a,ctx,record,kind,out):
    f,ticket=receipt(a,record,kind)
    phase=record['phase']
    start,end,dt=hand.bounds(ctx,phase)
    with scratch('cpt262_') as wd:
        path=wd/'input.cpt'
        shutil.copyfile(f,path)
        require(sha(path)==ticket['checkpoints'][f.name],'Checkpoint changed during inspection')
        text,err=cp.dump(ctx.tools,wd,'-cp',path)
        data=path.read_bytes()
        state,info=cp.parse(text,len(ctx.em3),a.member,phase,start,end,dt,kind,False)
        require(info['part']==ticket['parts'][f.name] and info['step']==ticket['steps'][f.name],
                'Stale checkpoint generation')
        require(int(cp.scalar(text,'energy history flags'))!=0 and int(cp.scalar(text,'ekin data flags'))!=0,
                'Checkpoint has no energy or kinetic history')
        if record['summary']['pcoupl']=='Parrinello-Rahman':
            require(int(cp.scalar(text,'state flags'))&8,'Missing box velocity for Parrinello-Rahman')
        hand.check_box(ctx,state[2],phase)
        ident=build.identity(ctx.c,state[0],state[2])
        cp.check_files(a.run_dir,info['outputs'])
        # A checkpoint has no atom names. Bind it to the full ordered TPR and
        # cross-check an independently saved labeled endpoint at a phase change.
        if kind=='handoff':
            final=a.run_dir/'end.g96'
            require(not final.is_symlink() and sha(final)==ticket['endpoint_sha256'],'Wrong accepted endpoint')
            raw=final.read_text('ascii')
            state=labeled_endpoint(raw,ctx.c,state)
            hand.check_box(ctx,state[2],phase)
            require(sha(final)==ticket['endpoint_sha256'],'Endpoint changed during inspection')
            ctx.start=raw
        require(read(a.run_dir/'run.json')==ticket,'Run changed during inspection')
    save(out/'checkpoint.json',dict(info,kind=kind,member=a.member,phase=phase,
        identity=ident,cpt_sha256=ticket['checkpoints'][f.name],run_record=sha(a.run_dir/'run.json')))
    save(out/'checkpoint.log',err)
    ev.archive(out/'checkpoint.txt.gz',text)
    return state,data,info,f


def stage(a,root):
    end=origin(a)
    origin_id=binding(a,end)
    tools=prepare.tools(a)
    poses,_=load_poses(a.job)
    record=None
    if a.action=='prepare':
        phase='NVT'
        cfg=pt.resolve(a)
        seeds=hand.seeds(a)
    else:
        record=minimize.verify_files(a.from_state)
        require(record['schema']==hand.SCHEMA and record['mode']=='FORMAL' and record['origin']==origin_id and
                record['phase'] in pt.PHASES and record['tpr_sha256']==sha(a.from_state/'input.tpr'),
                'Invalid or mismatched formal stage')
        cfg=pt.validate(record['protocol'])
        phase=record['phase']
        seeds=record['seeds']
    hand.validate_seeds(seeds)
    ctx=hand.origin(a,poses[a.member],cfg,seeds,tools,end)
    source=(ctx.em3,None,ctx.box)
    prior=None
    if record:
        with scratch('tpr262_') as temp:
            shutil.copyfile(a.from_state/'input.tpr',temp/'input.tpr')
            text,_=cp.dump(tools,temp,'-s','input.tpr')
            require(text.partition('inputrec:')[2]==ev.archive(a.from_state/'dump.txt.gz').partition('inputrec:')[2]
                    and 'inputrec:' in text,'TPR does not match the archived compiled input')
            build.audit.method((a.from_state/'effective.mdp').read_text('utf8'),text.partition('topology:')[0],
               build.settings(cfg,ctx.nonbonded,phase,ctx.seeds,False),state_input=True)
        kind='resume' if a.action=='recover' else 'handoff'
        source,prior,info,cpt=load_checkpoint(a,ctx,record,kind,root)
        if kind=='resume':
            dest=root/'resume'
            hand.recovery_copy(a.run_dir,dest,cpt,info['outputs'])
            require(sha(dest/'eq.cpt')==read(root/'checkpoint.json')['cpt_sha256'],'CPT changed after validation')
            shutil.copyfile(a.from_state/'input.tpr',dest/'input.tpr')
            require(sha(dest/'input.tpr')==record['tpr_sha256'] and
                    sha(a.run_dir/'run.json')==read(root/'checkpoint.json')['run_record'],
                    'Recovery inputs changed')
            save(root/'recovery.json',dict(member=a.member,phase=phase,checkpoint_step=info['step'],
                remaining_steps=hand.bounds(ctx,phase)[1]-info['step'],seeds=ctx.seeds,reseed=False,
                cwd='resume',argv=[str(tools[0]),'mdrun','-s','input.tpr','-deffnm','eq',
                                   '-c','end.g96','-cpi','eq.cpt','-append'],executed=False))
            minimize.publish(root,dict(schema=hand.SCHEMA,mode='RECOVERY_STAGED',origin=origin_id,phase=phase,
                stage_manifest=sha(a.from_state/'manifest.json'),mdrun=False,queued=False,steps_executed=0))
            return
        i=pt.PHASES.index(phase)+1
        require(i<len(pt.PHASES),'NPT3 ends the equilibration protocol')
        phase=pt.PHASES[i]
    stat,_=build.assess(ctx,phase,root,source,prior,False)
    require(binding(a,end)==origin_id,'Formal origin changed during preparation')
    save(root/'seeds.json',seeds)
    save(root/'protocol.json',cfg)
    shutil.copyfile(a.prepared/'charge-map.csv',root/'charge-map.csv')
    minimize.publish(root,dict(schema=hand.SCHEMA,mode='FORMAL',origin=origin_id,phase=phase,
        previous_sha256=sha(a.from_state/'manifest.json') if record else None,
        summary=stat,protocol=cfg,seeds=seeds,tpr_sha256=sha(root/'input.tpr'),
        mdrun=False,steps_executed=0,queued=False,equilibrated=False))

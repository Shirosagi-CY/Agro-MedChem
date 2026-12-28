"""One serial preview stage. Monitor synthetic samples as they arrive and seal decisions."""
import os
import numpy as np
import rules263 as rules,relay263 as relay,series263 as stream
from mw import require,save,read,sha,Review
from poses import csvrows

FLAGS=dict(synthetic=True,mdrun=False,queued=False,gaussian=False,actual_restart=False,
           steps_executed=0,equilibrated=False,simulation_ready=False,production_ready=False)


def publish(root,kind,**info):
    tmp=root/'progress.tmp'
    save(tmp,dict(state=kind,**info,**FLAGS))
    os.replace(tmp,root/'progress.json')


def table(folder,key,rows):
    if rows:
        (folder/key).write_bytes(relay.csv_bytes(rows))


def checkpoint(ctx,c,plan,energy,frames):
    phase='NPT3'
    binding=ctx.bindings[c.name][phase]
    cp=relay.recover_fixture(ctx,c,binding['cpt_step'])
    require(cp['step']==energy[-1]['step']==frames[-1]['step'] and plan['target']==c.name and
        plan['case']=='interrupt' and np.allclose(cp['box'],
        np.array([energy[-1][k] for k in stream.BOX]).reshape(3,3),rtol=6.e-6,atol=1.e-6)
        and frames[-1]['all_H_A']<1.e-6,'Inconsistent checkpoint boundary')
    return dict(schema='agro-263-synthetic-cpt-1',mode='SYNTHETIC',member=c.name,phase=phase,
        binding=binding,fixture=cp,offsets=relay.offsets(energy,frames),fixture_seed=plan['fixture_seed'],
        worker_stopped=True,continue_only=True,usable_for_md=False)


def short(rows):
    return {k:round(float(np.mean([x[k] for x in rows])),6) for k in rules.THERM}


def fault(message):
    if message:
        for label in ('LINCS WARNING','SETTLE FAILURE','FATAL ERROR'):
            if label in message.upper():
                raise ValueError(message.replace(label,label.replace(' ','_')))


def terminal(signal,last,finish,last_frame):
    if signal['exit_code']!=0:
        return 'ABNORMAL_EXIT'
    if last!=finish or last_frame!=finish:
        return 'EARLY_END'
    if not signal['cpt_present']:
        return 'MISSING_CHECKPOINT'


def blocks(analysis):
    data=analysis.get('metrics')
    if not data:
        return []
    step=analysis['block_ps']
    start=analysis['window_start_ps']
    return [dict(block=i+1,left_open_ps=start+i*step,end_ps=start+(i+1)*step,
        **{k:q['blocks'][i] for k,q in data.items()},pressure_sd_bar=data['pressure_bar']['block_sd'][i])
        for i in range(len(data['pressure_bar']['blocks']))]


def phase_run(ctx,plan,c,phase,root,source=None):
    folder=root/c.name/phase
    folder.mkdir(parents=True)
    cfg=ctx.cfg
    b=ctx.bindings[c.name][phase]
    lim=plan['thresholds']
    case=plan['case'] if c.name==plan['target'] and stream.CASES[plan['case']]==phase else 'normal'
    first,end,dt,stride,xtc=stream.grid(cfg,phase)
    pause=case=='interrupt' and source is None
    finish=b['cpt_step'] if pause else end
    accepted,frames,monitor,events=[],[],[],[]
    after=first
    receipt=None
    if source is not None:
        token=read(source/'checkpoint.json')
        require(token['worker_stopped'] is True and token['mode']=='SYNTHETIC' and token['binding']==b and
            token['member']==c.name and phase==token['phase']=='NPT3','Stopped matching checkpoint required')
        accepted,frames=relay.read_prefix(source,token)
        require(checkpoint(ctx,c,plan,accepted,frames)==token,'Checkpoint or seed changed')
        after=accepted[-1]['step']
        monitor=csvrows(source/'monitor.csv')
        # Rebuild the original types so the concatenated monitor uses the exact CSV rows.
        receipt=dict(source_stage_manifest=sha(source/'run.json'),checkpoint=sha(source/'checkpoint.json'),
            resume_step=after,next_step=after+stride,remaining_steps=end-after,seeds=b['seeds'],
            prefixes=token['offsets'],duplicate_samples=0,regenerated_velocities=False,
            ran_physical_engine=False,source_unchanged=True)
        save(folder/'resume.json',receipt)
        events.append(dict(event='RESUME',step=after,reason='VERIFIED_TEST_CPT'))
    record=dict(mode='SYNTHETIC',member=c.name,phase=phase,binding=b,thresholds=lim,
        source='RESUMED_TEST_CPT' if receipt else ('TEST_G96' if phase=='NVT' else 'TEST_CPT'),
        case=case,planned_end_step=end,pcoupl=cfg[phase]['pcoupl'],**FLAGS)
    elapsed=round(10/dt/stride)
    last=len(accepted)
    bad=None
    warn=None
    over={}
    signal=stream.instruments(c,cfg,phase,case)
    for key in ('warn_A','pause_A'):
        for f in reversed(frames):
            if f['ligand_A']<=lim[key]:
                break
            over[key]=f['time_ps']
    if receipt:
        events[:0]=read(source/'decision.json')['events'][:-1]
        warn=next((x for x in events if x['event']=='WARN'),None)
    prepared=stream.thermo(c,cfg,phase,case,plan['fixture_seed'],after,finish)
    publish(root,'MONITORING',member=c.name,phase=phase,step=after,planned_end_step=end)
    for sample in prepared:
        step=sample['step']
        expected=first+(len(accepted)+1)*stride
        try:
            fault(signal['alarms'].get(step))
            box=stream.validate(c,sample,phase,expected,dt,first)
            if (step-first)%xtc==0:
                f=dict(stream.clock(cfg,phase,step),**stream.frame(c,cfg,phase,step,box,case))
                frames.append(f)
                for key in ('warn_A','pause_A'):
                    if f['ligand_A']<=lim[key]:
                        over.pop(key,None)
                    else:
                        over.setdefault(key,f['time_ps'])
                        if f['time_ps']-over[key]>=lim['hold_ps']-1e-8:
                            if key=='warn_A' and warn is None:
                                warn=dict(event='WARN',step=step,reason='LIGAND_RMSD_WARNING',
                                    start_ps=over[key],time_ps=f['time_ps'],value_A=f['ligand_A'])
                                events.append(warn)
                            if key=='pause_A':
                                bad=dict(event='REVIEW',step=step,time_ps=f['time_ps'],start_ps=over[key],
                                    reason='LIGAND_RMSD_PAUSE',value_A=f['ligand_A'])
            accepted.append(sample)
        except (ValueError,Review,FloatingPointError) as exc:
            bad=dict(event='FAILED',step=expected,time_ps=round(expected*dt,9),
                observed_step=step,reason=str(exc))
        if len(accepted)>last and (len(accepted)%elapsed==0 or step==finish or bad):
            window=accepted[last:]
            last=len(accepted)
            info=dict(step=window[-1]['step'],time_ps=window[-1]['time_ps'],n=len(window),**short(window),
                last_ligand_A=frames[-1]['ligand_A'] if frames else '',
                max_abs_pressure_bar=max(abs(x['pressure_bar']) for x in window))
            monitor.append(info)
            publish(root,'MONITORING',member=c.name,phase=phase,planned_end_step=end,**info)
        if bad:
            break
    last=accepted[-1]['step'] if accepted else first
    if bad is None:
        error=terminal(signal,last,finish,frames[-1]['step'] if frames else None)
        if error:
            pos=min(last+stride,finish)
            bad=dict(event='FAILED',step=pos,time_ps=round(pos*dt,9),reason=error)
    if bad:
        events.append(bad)
        analysis=dict(status=bad['event'],reasons=[bad['reason']],warnings=[] if not warn else [warn['reason']],
            suggest_ps=0,first_issue=bad,metrics={},synthetic=True,equilibrium_confirmed=False)
    elif pause:
        token=checkpoint(ctx,c,plan,accepted,frames)
        save(folder/'checkpoint.json',token)
        events.append(dict(event='INTERRUPTED',step=last,reason='STOPPED_AT_TEST_CPT'))
        analysis=dict(status='INTERRUPTED',reasons=['STOPPED_AT_TEST_CPT'],warnings=[],suggest_ps=0,
            metrics={},synthetic=True,equilibrium_confirmed=False)
    else:
        analysis=rules.decide(phase,accepted,frames,cfg,lim,b['restraints']>0)
        if analysis['status']=='PASS' and phase!='NPT3':
            prior=read(ctx.a.states/c.name/phase/'checkpoint.json')
            actual=np.array([accepted[-1][k] for k in stream.BOX]).reshape(3,3)
            require(last==prior['step'] and frames[-1]['all_H_A']<1.e-6 and
                np.allclose(actual,prior['box_nm'],rtol=6.1e-6,atol=1.e-6),'Invalid test handoff')
    if receipt:
        for file,rows in [('energy.csv',accepted),('frames.csv',frames)]:
            require(relay.csv_bytes(rows).startswith((source/file).read_bytes()),'Rewritten checkpoint prefix')
        require(len(accepted)==(end-first)//stride and len(frames)==(end-first)//xtc,'Resume gap')
    if frames:
        analysis['peak_rmsd_A']=max(x['ligand_A'] for x in frames)
        analysis['final_rmsd_A']=frames[-1]['ligand_A']
        analysis['identity']=dict(samples=len(frames),C13=c.name[0],H28_H29_reference=ctx.states['members'][c.name][phase]['H28_H29_reference'],
            solute_hydrogens=len(c.hrows),orientations=len(c.centers),H28_H29_global=[int(i+1) for i in c.ids[27:29]])
    if accepted:
        peak=max(accepted,key=lambda r:abs(r['pressure_bar']-cfg['common']['pressure_bar']))
        analysis['pressure_peak']=dict(step=peak['step'],time_ps=peak['time_ps'],bar=peak['pressure_bar'])
    analysis['events']=events
    table(folder,'energy.csv',accepted)
    table(folder,'frames.csv',frames)
    table(folder,'monitor.csv',monitor)
    table(folder,'blocks.csv',blocks(analysis))
    save(folder/'decision.json',analysis)
    record.update(schema='agro-263-test-stage-1',status=analysis['status'],events=events,
        last_step=last,stream_status=signal if not signal['alarms'] else dict(signal,
            alarms={str(k):v for k,v in signal['alarms'].items()}),
        energy_samples=len(accepted),coordinate_samples=len(frames),
        files={f.name:sha(f) for f in sorted(folder.iterdir())})
    save(folder/'run.json',record)
    return analysis

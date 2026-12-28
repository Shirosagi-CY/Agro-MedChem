"""P2.6.4. Recheck synthetic decisions, archive plot data and audit an isolated endpoint pair."""
from argparse import ArgumentParser
from pathlib import Path
import csv,sys,shutil,tempfile,time
import numpy as np
from scipy.ndimage import median_filter
import balance,states,minimize,prepare,relay263 as relay,watch263 as watch,series263 as stream
import end264,simple264 as simple,rules263 as rules,protocol261 as pt,equilibrate as eq
from mw import require,read,sha,save
from poses import csvrows

SCHEMA='agro-3abv-264-audit-1'
SOURCES=('energy.csv','frames.csv','decision.json','run.json')


def rows(path):
    with path.open(encoding='utf-8-sig') as f:
        return [{k:(int(v) if k in ('step','H28_reference','H29_reference') else
                v if k=='C13' else float(v)) for k,v in r.items()} for r in csv.DictReader(f)]


def isolated(energy,policy):
    """For sensitivity only: clip nothing, substitute only a rare one-sample excursion."""
    require(policy in ('isolated','strict'),'Bad outlier policy')
    clean=list(energy)
    audit=[]
    if len(energy)<41:
        return clean,audit
    for key in rules.THERM[:3]:
        p=key=='pressure_bar'
        x=rules.series(energy,key)
        require(np.isfinite(x).all(),'Nonfinite observation')
        med=median_filter(x,size=41,mode='nearest')
        dev=abs(x-med)
        mad=median_filter(dev,size=41,mode='nearest')*1.4826
        scale=np.maximum(mad,10. if p else .2)
        cand=(dev>np.maximum(6*scale,250. if p else 8.))
        mask=np.convolve(cand.astype(int),np.ones(5,dtype=int),'same')
        for i in np.flatnonzero(cand):
            eligible=(20<=i<len(x)-20 and mask[i]==1 and dev[i]<=(1500 if p else 12) and
                 max(dev[i-1],dev[i+1])<=3*scale[i] and cand.sum()<=max(1,len(x)//1000))
            use=bool(eligible and policy=='isolated')
            if use:
                clean[i]=dict(clean[i],**{key:float(med[i])})
            audit.append(dict(step=energy[i]['step'],time_ps=energy[i]['time_ps'],metric=key,
                raw=float(x[i]),median=float(med[i]),flag='SENSITIVITY_ONLY' if use else 'KEEP_RAW'))
    return clean,audit


def trace(energy,frames,phase,cfg,d):
    # Aggregate independently inside each stage, no crossing an ensemble boundary.
    width=float(cfg['common']['trajectory_ps'])
    graph=[]
    start=energy[0]['time_ps']-energy[0]['stage_ps']
    ek=rules.THERM
    fk=rules.GEOM+tuple(k for k in frames[0] if k.endswith(('_min_A','_O16_A','_contact','_hbond','_plane_A')))
    j=k=0
    for i in range(1,1+int(np.ceil(energy[-1]['stage_ps']/width))):
        ei,fi=j,k
        while j<len(energy) and energy[j]['stage_ps']<=i*width+1e-7:
            j+=1
        while k<len(frames) and frames[k]['stage_ps']<=i*width+1e-7:
            k+=1
        if k==fi or j==ei:
            continue
        step=energy[j-1]['time_ps']
        r=dict(phase=phase,time_ps=step,stage_ps=round(step-start,9),
            in_window=int(step>d.get('window_start_ps',float('inf'))),energy_count=j-ei,frames=k-fi)
        for data,keys in ((energy[ei:j],ek),(frames[fi:k],fk)):
            for field in keys:
                x=rules.series(data,field)
                r[field]=float(x.mean())
                if field in ('pressure_bar','ligand_A'):
                    r[field+'_lo']=float(x.min())
                    r[field+'_hi']=float(x.max())
        graph.append(r)
    return graph


def stage(c,phase,config,folder,queue,policy):
    run=read(folder/'run.json')
    d=read(folder/'decision.json')
    status=d['status']
    require(run['mode']=='SYNTHETIC' and run['member']==c.name and run['phase']==phase and
        run['status']==status and status in ('PASS','EXTEND','REVIEW','FAILED','INTERRUPTED') and
        not run['steps_executed'] and not run['mdrun'],'Wrong stage receipt')
    energy=rows(folder/'energy.csv') if (folder/'energy.csv').is_file() else []
    frames=rows(folder/'frames.csv') if (folder/'frames.csv').is_file() else []
    first,end,dt,stride,xtc=stream.grid(config,phase)
    require(len(energy)==run['energy_samples'] and len(frames)==run['coordinate_samples'],'Wrong sample count')
    if status=='PASS':
        require(d['status']==status and not d['reasons'] and run['last_step']==end and len(energy)*stride==len(frames)*xtc==end-first,
                'Early endpoint')
    for i,f in enumerate(frames,1):
        require(f['step']==first+xtc*i and abs(f['time_ps']-f['step']*dt)<1.e-6
           and f['C13']==c.name[0] and f['C9_volume6_A3']<0 and
           [f['H28_reference'],f['H29_reference']]==[int(r['reference_row']) for r in c.rows[27:29]]
           and all(np.isfinite(x) for k,x in f.items() if k!='C13'),'Frame identity or time changed')
    expected=np.arange(1,len(energy)+1)*stride+first
    require(np.array_equal(rules.series(energy,'step'),expected) and
        np.allclose(rules.series(energy,'time_ps'),expected*dt,atol=1.e-7,rtol=0),'Energy clock')
    if energy:
        if phase=='NPT' or 'NPT' in config:
            for i,row in enumerate(energy,1):
                stream.validate(c,row,phase,first+i*stride,dt,first)
        cells=np.array([[r[k] for k in stream.BOX] for r in energy]).reshape(-1,3,3)
        vol=np.linalg.det(cells)
        require(np.isfinite(np.array([list(r.values()) for r in energy])).all() and (vol>0).all() and
            (np.abs(vol-rules.series(energy,'volume_nm3'))<1.e-4).all() and
            (np.abs(vol*rules.series(energy,'density_kg_m3')-c.mass_da*stream.DALTON)<.01).all(),
            'Invalid cell, density, mass or sample')
    clean,outliers=isolated(energy,policy)
    robust={}
    if d.get('metrics'):
        constrained=config[phase]['protein']!='none' or config[phase]['ligand']!='none'
        raw=rules.decide(phase,energy,frames,config,queue['thresholds'],constrained)
        require(all(d[k]==v for k,v in raw.items()),'Recomputed decision differs')
        test=rules.decide(phase,clean,frames,config,queue['thresholds'],constrained) if outliers else raw
        robust=dict(status=test['status'],reasons=test['reasons'],means={k:test['metrics'][k]['mean']
            for k in rules.THERM[:3]},raw_preserved=True)
    if status=='PASS':
        require(d.get('metrics') and robust.get('status')=='PASS','Outlier sensitivity changed acceptance, review required')
    data=trace(energy,frames,phase,config,d) if energy and frames else []
    evidence=dict(status=status,pcoupl=run['pcoupl'],samples=len(energy),frames=len(frames),
        synthetic=True,position_restraints=(config[phase]['protein']!='none' or config[phase]['ligand']!='none'),
        last_step=run['last_step'],planned_last=end,begin_ps=round(first*dt,9),end_ps=round(end*dt,9),
        outliers=outliers,sensitivity=robust,decision=d,hashes={k:sha(folder/k) for k in SOURCES if (folder/k).is_file()})
    return evidence,data,(energy[-1],frames[-1]) if energy and frames else None


def initialize(a):
    require(a.batch.is_dir() and not a.batch.is_symlink() and not any(z.is_symlink() for z in a.batch.rglob('*')),
            'Unlinked sealed archive required')
    archive=minimize.verify_files(a.batch)
    p=archive['queue']
    require(read(a.batch/'queue.json')==p and all(archive[k]==p[k]==v for k,v in watch.FLAGS.items()),
            'Wrong queue or execution markers')
    compact=archive['schema']==simple.SCHEMA
    require(archive['mode']=='SYNTHETIC' and not any(archive[k] for k in
        ('production_ready','equilibrated','mdrun','queued','steps_executed')),'Synthetic input required')
    if compact:
        require(not a.paused,'A simple preview has no four-stage pause')
        ctx=simple.inputs(a)
        require(p==simple.plan(ctx,p['seeds'],p['fixture_seed'],p['case']),'Wrong compact lineage')
        require(sha(a.batch/'ligand-map.csv')==sha(a.prepared/'charge-map.csv'),'Wrong charge map')
        for name,c in ctx.systems.items():
            for k in simple.PHASES:
                where=a.batch/name/k
                if not where.is_dir():
                    continue
                check=read(where/'checks.json')
                run=read(where/'run.json')
                first,last,_=simple.build.times(ctx.cfg,k)
                require(check['phase']==k and check['molecule']==name and check['nsteps']==check['steps_executed']==0
                    and run['template']==sha(where/'state.mdp') and run['seed']==p['seeds'][name]
                    and check['init_step']==first and check['planned_last_step']==last
                    and check['pcoupl']==ctx.cfg[k]['pcoupl']==run['pcoupl']
                    and bool(sum(check['position_restraints'].values()))==(k=='NVT')
                    and check['cip']['13']==name[0] and check['c9_sign']==-1 and
                    check['H28_H29_reference']==[int(r['reference_row']) for r in c.rows[27:29]],
                    'Bad compiled state or atom binding')
        if a.full_replay:
            simple.batch(ctx,p,a.batch,True)
    else:
        require(archive['schema']==balance.SCHEMA and a.states and a.templates,'Supply --states and --templates')
        ctx=relay.inputs(a,p['residues'])
        balance.replay(ctx,a.batch,a.paused)
    return ctx,archive,compact


def generate(a,root,verify=False):
    ctx,archive,compact=initialize(a)
    batch=a.batch
    source=sha(batch/'manifest.json')
    phases=simple.PHASES if compact else pt.PHASES
    p=archive['queue']
    if not verify:
        root.mkdir()
    metadata=dict(schema=SCHEMA,route='simple' if compact else 'standard',source=source,
        mode='SYNTHETIC',outlier_policy=a.outliers,protocol=p['protocol'],seeds=p['seeds'],
        thresholds=p['thresholds'],source_case=p['case'],phases=list(phases),members={},**watch.FLAGS)
    eq.copy(batch/'alignment.ndx',root/'alignment.ndx',verify)
    eq.copy(batch/'ligand-map.csv',root/'ligand-map.csv',verify)
    eq.copy(batch/'hydrogens.csv',root/'hydrogens.csv',verify)
    mapping=csvrows(batch/'ligand-map.csv')
    require([r for r in mapping if r['element']=='H']==csvrows(batch/'hydrogens.csv') and
        sha(batch/'alignment.ndx')==sha(a.stages/'alignment.ndx'),'Atom ledger or fit group changed')
    summaries=[]
    flags=[]
    for name,c in ctx.systems.items():
        folder=root/name
        if not verify:
            folder.mkdir()
        atom_rows=[r for r in mapping if r['molecule']==name]
        end264.atom_check(c,atom_rows)
        eq.emit(folder,'atoms.csv',atom_rows,verify)
        info=dict(stages={},fit=len(c.fit),hydrogens=len(c.hrows),mass_Da=c.mass_da,
            atom_count=len(c.ref),pose_id=c.p['pose_id'],charge_source=c.rows[0]['charge_source'])
        states_by_stage={}
        data=[]
        final=None
        for phase in phases:
            raw=batch/name/phase
            cfg=simple.config(phase) if compact else ctx.cfg
            if not raw.is_dir():
                require(any(v!='PASS' for v in states_by_stage.values()) or archive['members'][name]=='PENDING',
                        'Missing stage without blocker')
                states_by_stage[phase]='PENDING' if archive['members'][name]=='PENDING' or 'INTERRUPTED' in states_by_stage.values() else 'BLOCKED'
                summaries.append(dict(member=name,phase=phase,status=states_by_stage[phase],
                    window_begin_ps='',end_ps='',**{k:'' for k in rules.THERM+rules.GEOM},
                    reasons='WAIT_FOR_RESUME' if states_by_stage[phase]=='PENDING' else 'PREVIOUS_STAGE_NOT_ACCEPTED',
                    suggest_ps='',production_ready=False))
                continue
            require(all(v=='PASS' for v in states_by_stage.values()),'Continued after hold')
            s,series,final=stage(c,phase,cfg,raw,p,a.outliers)
            info['stages'][phase]=s
            states_by_stage[phase]=s['status']
            data.extend(series)
            d=s['decision']
            flags.extend(dict(member=name,phase=phase,**r) for r in s['outliers'])
            if d.get('metrics'):
                eq.emit(folder,phase+'-blocks.csv',watch.blocks(d),verify)
            summaries.append(dict(member=name,phase=phase,status=s['status'],
                window_begin_ps=d.get('window_start_ps',''),end_ps=d.get('window_end_ps',''),
                **{k:d.get('metrics',{}).get(k,{}).get('mean','') for k in rules.THERM+rules.GEOM},
                reasons=' | '.join(d['reasons']),suggest_ps=d['suggest_ps'],production_ready=False))
        eq.emit(folder,'curves.csv',data,verify)
        terminal=phases[-1]
        link=dict(batch=source,original_pose=sha(c.p['source']/'pose.sdf'),atom_map=sha(folder/'atoms.csv'),
            charge_map=sha(a.prepared/'charge-map.csv'),index=sha(c.folder/'index.ndx'),
            preparation=sha(a.prepared/'manifest.json'),system_map=sha(c.folder/'system-map.csv.gz'),
            template_topology=sha(c.folder/'topol.top'),seeds=p['seeds'][name])
        eq.copy(c.folder/'system-map.csv.gz',folder/'system-map.csv.gz',verify)
        eq.copy(c.folder/'index.ndx',folder/'index.ndx',verify)
        pair=None
        if all(v=='PASS' for v in states_by_stage.values()):
            require(archive['members'][name]=='PASS' and not info['stages'][terminal]['position_restraints'],
                    'Unaccepted or restrained terminal stage')
            src=(batch if compact else a.states)/name/terminal
            require(not any(read(src/'checks.json')['position_restraints'].values()),'Terminal restraint mismatch')
            pair=end264.pair(c,cfg,terminal,*final,src,folder,None if verify else prepare.tools(a),verify)
        gate=end264.gate(name,terminal,states_by_stage,pair,link,p.get('blocking',p.get('blockers',[])))
        eq.emit(folder,'handoff.json',gate,verify)
        info['handoff']=gate
        metadata['members'][name]=info
        print(name,states_by_stage,'PAIR' if pair else 'NO ENDPOINT','PRODUCTION BLOCKED',flush=True)
    eq.emit(root,'outliers.csv',flags,verify)
    eq.emit(root,'summary.csv',summaries,verify)
    eq.emit(root,'audit.json',metadata,verify)
    require(sha(batch/'manifest.json')==source and minimize.verify_files(batch)==archive,'Input changed')
    doc=dict(schema=SCHEMA,source=source,mode='SYNTHETIC',route=metadata['route'],policy=a.outliers,
             source_status=archive['status'],**watch.FLAGS)
    if verify:
        old=minimize.verify_files(root)
        require(dict(doc,files=old['files'])==old,'Unexpected archived state')
    else:
        minimize.publish(root,doc)
    # Downstream static checks reuse the verified in-memory atom ledgers.
    return ctx


def parser():
    cli=ArgumentParser(description=__doc__,allow_abbrev=False)
    sub=cli.add_subparsers(dest='action',required=True)
    for verb in ('preview','verify'):
        p=sub.add_parser(verb,allow_abbrev=False)
        for k in (*relay.INPUTS,'batch','paused'):
            p.add_argument('--'+k,type=Path,required=k not in ('states','templates','paused'))
        p.add_argument('--full-replay',action='store_true',help='Also regenerate the full 100 ps synthetic stream')
        if verb=='preview':
            p.add_argument('--out',type=Path,required=True)
            p.add_argument('--outliers',choices=['strict','isolated'],default='isolated')
            p.add_argument('--gmx')
            p.add_argument('--gmxlib',type=Path)
        else:
            p.add_argument('--check',type=Path,required=True)
    return cli


def run(a):
    if a.action=='verify':
        a.outliers=minimize.verify_files(a.check)['policy']
        generate(a,a.check,True)
    else:
        target=simple.new_dir(a)
        target.parent.mkdir(parents=True,exist_ok=True)
        with tempfile.TemporaryDirectory(dir=str(target.parent),prefix='stage264_') as tmp:
            folder=Path(tmp)/'new'
            generate(a,folder)
            for i in range(8):
                require(not target.exists(),'Output appeared during audit')
                try:
                    folder.rename(target)
                    break
                except OSError as exc:
                    if getattr(exc,'winerror',None) not in (5,32):
                        raise
                    if i==7:
                        shutil.copytree(folder,target)
                        require(minimize.verify_files(target)==minimize.verify_files(folder),'Copy differs')
                        break
                    time.sleep(.04*2**i)
    print('P2.6.4',a.action,'ZERO STEPS, NO PRODUCTION RELEASE')


if __name__=='__main__':
    try:
        run(parser().parse_args())
    except Exception as exc:
        sys.exit('P2.6.4 REVIEW: '+str(exc))

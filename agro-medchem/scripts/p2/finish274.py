"""P2.7.4. Audit a sealed 3ABV mode B synthetic production archive. No execution entry point."""
import argparse,sys,shutil,json,gzip,tempfile,time,csv
from pathlib import Path
import numpy as np
import worker273 as w,trajectory274 as tr
from mw import require,read,save,sha,table

SCHEMA='agro-274-synthetic-1'
FLAGS=dict(w.FLAGS,analysis_ready=False,restartable=False,physical_trajectory=False,
           native_production_verified=False,resp2_written=False)
NAMES=w.NAMES
END=('SAMPLED','TEST_COMPLETE')
sim=w.sim
cp=w.cp


def log_check(folder,plan,s):
    name=s['member']
    text=(folder/'production.log').read_text('utf8')
    state=s['state']
    clock=plan['clock']
    resources=plan['resources']
    last=s['observed_step']
    job=plan['jobs'][name]
    require(s['part']==(3 if s['recovery'] else 2) and s['start_step']==(
            s['recovery']['checkpoint_step'] if s['recovery'] else clock['initial_step']),'Invalid segment origin')
    lines=['SYNTHETIC ONLY | '+name+' | part '+str(s['part'])+' | '+job['task'],
           'TEST ALLOCATION '+json.dumps(resources,sort_keys=True),'BEGIN '+str(s['start_step'])]
    progress=w.csvrows(folder/'progress.csv')
    checkpoints=[]
    for i,r in enumerate(progress,1):
        step=s['start_step']+i*plan['tick_steps']
        stamp=sim.stamp(clock,step)
        lines.append('Step '+str(step)+' Time '+str(stamp['relative_ps'])+' ps')
        ok=step<=last
        require((ok or i==len(progress) and state in ('FAILED','HOLD')) and
            int(r['step'])==min(step,last) and r['status']==(state if i==len(progress) else 'RUNNING')
            and float(r['time_ps'])==sim.stamp(clock,min(step,last))['time_ps'] and
            float(r['relative_ps'])==sim.stamp(clock,min(step,last))['relative_ps'],'Inconsistent progress')
        if not ok and job['signal'] in sim.LOG:
            lines.append(sim.LOG[job['signal']].format(atom=7576,parent=7557))
        if ok and int(r['heartbeat_s'])%(60*resources['cpt_min'])==0 and job['signal']!='stale-cpt':
            lines.append('COMMITTED '+str(step))
            checkpoints.append(step)
        require(r['latest_cpt_step']==(str(checkpoints[-1]) if checkpoints else ''),'Unverified CPT progress')
    require(checkpoints==s['checkpoint_steps'] and s['simulated_complete']==(state=='TEST_COMPLETE')
            and not s['physical_completion'],'Unexpected checkpoint sequence or completion')
    if state in END:
        require(s['exit_code']==0 and s['worker_stopped'] and last==plan['stop_step']
            and s['percent']==round(100*(last-clock['initial_step'])/clock['planned_steps'],6)
            and (state=='TEST_COMPLETE')==(last==clock['target_step'])
            and not any(w.watch.read_log(text)),'Unexpected termination or log alarm')
        if last not in checkpoints:
            lines.append('COMMITTED '+str(last))
        lines.append('END TEST '+str(last))
    require(text=='\n'.join(lines)+'\n','Unrecognized, incomplete or changed log '+name)
    return text


def origin(a,doc):
    p=doc['plan']
    require(set(p['options'])==set(w.OPTS),'Unknown run options')
    for k,v in p['options'].items():
        setattr(a,k,v)
    src,systems=w.sources(a)
    expected=w.schedule(a,src,systems)
    require(p==expected,'Different route, program, task, charge map, seed or resource policy')
    tools=w.prepare.tools(a)
    require(sha(Path(tools[0]))==p['gmx_sha256'],'Different gmx for synthetic checkpoint verification')
    return systems,tools


def parent(a,doc):
    require(bool(doc['parent'])==(a.paused is not None),'Provide --paused only for a resumed archive')
    if not doc['parent']:
        require(not any(v.get('recovery') for v in doc['members'].values()),'Missing interruption provenance')
        return
    old=w.verify(a.paused)
    require(sha(a.paused/'manifest.json')==doc['parent'] and old['plan']==doc['plan'] and
            not old['parent'] and old['status']=='INTERRUPTED','Wrong parent manifest or run')
    count=0
    for n,s in doc['members'].items():
        prev=old['members'][n]
        if prev['state']=='INTERRUPTED':
            count+=1
            require(s.get('recovery') and s['part']==3,'Missing resumed member')
        else:
            require(not s.get('recovery'),'Unexpected second recovery')
            if prev['state']!='QUEUED':
                require(prev==s and w.r.minimize.inventory(a.paused/n)==w.r.minimize.inventory(a.source/n),
                        'Previously completed or blocked member changed')
    require(count==1,'Require one interruption')
    return old


def outcomes(s,events,terminal):
    state=s['state']
    complete=state=='TEST_COMPLETE'
    levels={v['level'] for v in events}
    if state in ('BLOCKED','QUEUED'):
        quality='NO_DATA'
    elif state in ('FAILED','REVIEW','HOLD') or levels.intersection(('FAILED','REVIEW','HOLD','WARN')):
        quality='REVIEW'
    elif levels.intersection(('OBSERVATION','NOTE')):
        quality='ANNOTATED'
    else:
        quality='NO_ALERT'
    require(complete==bool(terminal),'Completion and terminal evidence disagree')
    return dict(source_state=state,coverage='FULL' if complete else 'NO_DATA' if 'part' not in s else 'PARTIAL',
                quality=quality,synthetic_analysis=complete and quality in ('NO_ALERT','ANNOTATED'),
                reason=s.get('reason',''),events=events)


def inspect_member(a,doc,old,systems,tools,root,name):
    p=doc['plan']
    s=doc['members'][name]
    job=p['jobs'][name]
    folder=a.source/name
    out=root/name
    out.mkdir()
    require(name==s['member'] and s['state'] in (*END,'REVIEW','FAILED','HOLD','INTERRUPTED','BLOCKED','QUEUED'),
            'Unknown member or status')
    base=dict(member=name,task=job['task'],upstream=job['upstream'],target_step=p['clock']['target_step'],
              charge_source='ZERO_PLACEHOLDER',reference_H28_H29=job['hydrogen_rows'],
              analysis_ready=False,restartable=False,mode='SYNTHETIC',terminal=None,recovery=None)
    if 'part' not in s:
        require(s['state'] in ('BLOCKED','QUEUED'),'Missing attempt')
        return dict(base,**outcomes(s,[],None))
    c=systems[name]
    require(c.rows==w.csvrows(folder/'atoms.csv') and c.name==name and len(c.ref)==114660 and c.n==7590 and
            s['identity']==job['identity'] and int(c.ids[8])==7556 and list(c.ids[27:29])==[7575,7576],
            'Unexpected 3ABV atom map or size')
    text=log_check(folder,p,s)
    rec=s['recovery']
    prior=None
    if rec:
        prior=a.paused/name
        stopped=old['members'][name]
        log_check(prior,p,stopped)
        _,receipt=cp.restore(prior,p,c,stopped,tools,rec['choice']=='previous')
        require(rec==receipt and c.rows==w.csvrows(prior/'atoms.csv'),'Invalid restored checkpoint or mapping')
    e,f,report=tr.collect(folder,prior,p,s)
    m=tr.replay(out,c,p,e,f,rec)
    require(m.last==s['observed_step'],'Wrong effective series end')
    events=read(folder/'events.json')
    require(all(v in events for v in m.events),'Missing derived monitoring alerts')
    if s['state'] in END:
        require(events==m.events,'Unexpected events after replay')
    for key in ('windows','batches'):
        require(cp.encoded(getattr(m,key))==gzip.decompress((folder/(key+'.csv.gz')).read_bytes()),
                'Derived statistics changed '+key)
    terminal=None
    if s['state']=='TEST_COMPLETE':
        require(s['witnesses']=={'terminal':m.last} and m.last==e[-1]['step']==f[-1]['step']==p['clock']['target_step']
                and not report['energy']['remaining'] and not report['frames']['remaining'],'Missing final records')
        proof,state=cp.witness(p,c,m,m.last,s['part'],text,tools,'terminal')
        require(proof==read(folder/'terminal.json') and proof['identity']==s['identity'] and
                abs(np.linalg.det(state[2])-e[-1]['volume_nm3'])<.06,'Terminal CPT, cell or prefix mismatch')
        x,box,_=sim.coords(c,f[-1]['relative_ps'],job['signal'])
        w.r.cp.compare(state[0][:c.n],x/10,'terminal solute')
        w.r.cp.compare(state[2],box/10,'terminal box')
        terminal=proof
        save(out/'terminal.json',proof)
    for file in ('atoms.csv','energy.csv.gz','frames.csv.gz','events.json','production.log','progress.csv',
                 'batches.csv.gz','windows.csv.gz'):
        shutil.copyfile(folder/file,out/file)
    shutil.copyfile(c.folder/'system-map.csv.gz',out/'system-map.csv.gz')
    for fname in ('original-atoms.csv','original-pose.sdf'):
        shutil.copyfile(c.folder/fname,out/fname)
    base.update(step=m.last,part=s['part'],relative_ps=sim.stamp(p['clock'],m.last)['relative_ps'],
        series=report,terminal=terminal,recovery=rec,identity=s['identity'],tpr_dump_sha256=job['tpr_dump'],
        ligand_atoms=len(c.ids),solute_atoms=c.n,system_atoms=len(c.ref),ligand_hydrogens=16,
        alignment_rows=(c.fit+1).tolist(),pose_id=c.p['pose_id'],ld_seed=job['ld_seed'])
    return dict(base,**outcomes(s,events,terminal))


def handoff(row,info,folder):
    ok=row['synthetic_analysis']
    use=['index.csv.gz','solute.npz','frames.csv.gz','energy.csv.gz','atoms.csv','system-map.csv.gz',
         'original-atoms.csv','original-pose.sdf','events.json','terminal.json'] if ok else []
    return dict(schema='agro-274-handoff-1',**FLAGS,member=row['member'],task=row['task'],
        source=info['source'],parent=info['parent'],route=info['route'],clock=info['clock'],
        identity=row.get('identity'),charge_source=row['charge_source'],reference_H28_H29=row['reference_H28_H29'],
        scope='SYNTHETIC_SOLUTE_ONLY' if ok else 'DIAGNOSTICS_ONLY',synthetic_analysis=ok,
        prerequisite='verify sealed P2.7.4 archive and member before analysis',
        time_axis='production (initial_step, target_step], ps',coordinates='pre-fit intact solute, 1-based, angstrom',
        solvent=False,fit_rows=row.get('alignment_rows'),physical_cpt=None,physical_xtc=None,production_tpr=None,
        allowed_files={file:sha(folder/file) for file in use})


def verify(root):
    info=w.r.src.sealed(root)
    require(info['schema']==SCHEMA and all(info[k]==v for k,v in FLAGS.items()) and
            tuple(info['members'])==NAMES and not any(f.suffix.lower() in
             ('.cpt','.tpr','.xtc','.edr','.g96','.trr','.chk') or f.name=='.worker.lock'
             for f in root.rglob('*')),'Wrong audit type or unsafe files')
    clock=info['clock']
    for name,row in info['members'].items():
        folder=root/name
        require(row['member']==name and row==read(folder/'result.json') and
            read(folder/'handoff.json')==handoff(row,info,folder),'Altered member or handoff')
        require(row['target_step']==clock['target_step'] and not row['analysis_ready'] and not row['restartable'] and
                all(row[k]==v for k,v in outcomes(dict(state=row['source_state'],reason=row['reason'],
                    **({'part':row['part']} if 'part' in row else {})),row['events'],row['terminal']).items()),
                'Invalid endpoint or review status')
        if 'part' not in row:
            require(not row['synthetic_analysis'],'Blocked member cannot be handed off')
            continue
        mapping=w.csvrows(folder/'atoms.csv')
        validate_map(mapping,name,row)
        validate_origin(folder,mapping,row)
        end=row['step']
        cut=(row['recovery'] or {}).get('checkpoint_step',end)
        for kind in ('energy','frames'):
            series=row['series'][kind]
            records=cp.data(folder,kind)
            count=0
            xyz=tr.solute(folder) if kind=='frames' else None
            stride=clock['intervals_steps']['nstenergy' if kind=='energy' else 'nstxout-compressed']
            for count,v in enumerate(records,1):
                step=clock['initial_step']+count*stride
                stamp=sim.stamp(clock,step)
                require(all(v[k]==y for k,y in stamp.items()),'Timeline changed')
                if xyz:
                    ix,x,box=next(xyz)
                    require(all(float(ix[k])==y for k,y in stamp.items()) and int(ix['part'])==(3 if step>cut else 2)
                        and v['C13']==name[0] and v['C9_volume6_A3']*row['identity']['c9_sign']>0 and
                        [v['H28_reference'],v['H29_reference']]==row['reference_H28_H29'],'Frame binding mismatch')
            require(count==series['count'] and end==clock['initial_step']+count*stride and
                    (not count or not xyz or next(xyz,None) is None),'Changed frame count')
        if row['terminal']:
            t=read(folder/'terminal.json')
            require(end==clock['target_step']==t['step'] and t==row['terminal'] and t['task']==row['task']
                    and t['identity']==row['identity'] and t['part']==row['part'] and t['member']==name and
                    not t['restartable'] and not t['physical_history'],'Changed terminal binding')
            for field,kind in [('thermal','energy'),('frames','frames')]:
                buf=gzip.decompress((folder/(kind+'.csv.gz')).read_bytes())
                require(t['output_prefixes'][field]==dict(bytes=len(buf),sha256=cp.digest(buf)),'CPT series mismatch')
            log=(folder/'production.log').read_text('utf8')
            post='END TEST '+str(end)+'\n'
            prefix=log[:-len(post)].encode('utf8')
            require(log.endswith(post) and t['output_prefixes']['log']==dict(bytes=len(prefix),
                    sha256=cp.digest(prefix)),'Terminal log mismatch')
    require(info['accepted']==[n for n,v in info['members'].items() if v['synthetic_analysis']],'Wrong handoff set')
    return info


def validate_map(rows,name,row):
    ref=[int(v['reference_row']) for v in rows]
    require(len(rows)==42 and sorted(ref)==list(range(1,43)) and ref[27:29]==row['reference_H28_H29']==
            ([28,29] if name=='R-Pyd' else [29,28]) and row['identity']['cip']=={'13':name[0]} and
            sum(r['element']=='H' for r in rows)==16,'Bad reference or chirality')
    for i,r in enumerate(rows,1):
        require(int(r['system_row'])==7548+i==int(r['dump_index'])+1 and int(r['member_row'])==int(r['itp_row'])==i
                and r['molecule']==name and r['pose_id']==row['pose_id'] and r['atom']==r['element']+str(i)
                and not r['resp2_e'] and r['charge_source']=='ZERO_PLACEHOLDER','Changed ligand numbering')
        if r['element']=='H':
            parent=int(r['parent_row'])
            require(1<=parent<=42 and rows[parent-1]['element']!='H' and
                int(r['parent_system'])==7548+parent and int(r['reference_parent'])==ref[parent-1] and
                (i not in (28,29) or parent==9),'Hydrogen parent mismatch')


def validate_origin(folder,rows,row):
    docking=w.csvrows(folder/'original-atoms.csv')
    require(len(docking)==len(rows) and all(u['reference']=='R-Pyd' and all(u[k]==v[k] for k in
            ('molecule','element','member_row','reference_row','parent_row')) for u,v in zip(docking,rows)),
            'Member or reference index differs from original docking')
    require(row['identity']['H28_H29_reference']==row['reference_H28_H29'] and
            row['identity']['parents']==3812 and row['identity']['orientation_count']==1545 and
            row['charge_source']=='ZERO_PLACEHOLDER','Wrong geometry or charge basis')
    count=0
    with gzip.open(folder/'system-map.csv.gz','rt',encoding='utf-8-sig',newline='') as fp:
        for count,r in enumerate(csv.DictReader(fp),1):
            require(int(r['system_row'])==count==int(r['dump_index'])+1,'Noncontiguous global atom map')
            if 7549<=count<=7590:
                v=rows[count-7549]
                require(r['molecule_type']=='LIG' and r['local_row']==v['member_row'] and
                        all(r[k]==v[k] for k in ('atom','reference_row','parent_system','system_row')),
                        'Ligand mismatch with full-system atom table')
    require(count==row['system_atoms']==114660,'Truncated system map')
    if row['series']['frames']['count']:
        with np.load(folder/'solute.npz',allow_pickle=False) as f:
            require(f['fit_rows'].tolist()==row['alignment_rows'] and
                f['heavy_rows'].tolist()==[int(r['system_row']) for r in rows if r['element']!='H'],
                'Alignment or heavy-atom selection changed')


def analyze(root,member):
    """The downstream synthetic consumer must use this gate, never a loose NPZ."""
    info=verify(root)
    require(member in info['accepted'],'No synthetic handoff for '+member)
    return tr.solute(root/member)


def preview(a):
    doc=w.verify(a.source)
    source=sha(a.source/'manifest.json')
    old=parent(a,doc)
    systems,tools=origin(a,doc)
    p=doc['plan']
    require(not a.out.exists() and not a.out.is_symlink() and all(
            not isinstance(v,Path) or v.resolve() not in a.out.resolve().parents
            for k,v in vars(a).items() if k!='out'),'Use a fresh directory outside all inputs')
    a.out.parent.mkdir(parents=True,exist_ok=True)
    info=dict(schema=SCHEMA,source=source,parent=doc['parent'],route=p['route'],clock=p['clock'],
              limits=p['limits'],resources=p['resources'],inputs=p['hashes'],case=p['options']['case'],
              targets={n:{k:j.get(k) for k in ('temperature_K','pressure_bar','npt')} for n,j in p['jobs'].items()},
              members={},accepted=[],**FLAGS)
    with tempfile.TemporaryDirectory(dir=str(a.out.parent),prefix='audit274_') as work:
        root=Path(work)/'output'
        root.mkdir()
        summary=[]
        for name in NAMES:
            row=inspect_member(a,doc,old,systems,tools,root,name)
            info['members'][name]=row
            if row['synthetic_analysis']:
                info['accepted'].append(name)
            save(root/name/'result.json',row)
            save(root/name/'handoff.json',handoff(row,info,root/name))
            summary.append({k:row.get(k,'') for k in ('member','source_state','coverage','quality','step',
                'target_step','relative_ps','synthetic_analysis','analysis_ready','reason')})
            print(name,row['coverage'],row['quality'],flush=True)
        table(root/'summary.csv',summary)
        require(w.r.src.sealed(a.source)==doc and sha(a.source/'manifest.json')==source and
            (not old or w.r.src.sealed(a.paused)==old and sha(a.paused/'manifest.json')==doc['parent']),
            'Run changed during verification')
        for k,path in [('checked',a.checked),('audit',a.audit),('ready',a.ready),('hardware',a.hardware or a.ready)]:
            require(w.r.src.sealed(path) and sha(path/'manifest.json')==p['hashes'][k],'Changed source '+k)
        manifest=w.r.minimize.publish(root,info)
        require(verify(root)==manifest,'Failed publication check')
        for attempt in range(10):
            try:
                require(not a.out.exists() and not a.out.is_symlink(),'Output already present')
                root.rename(a.out)
                break
            except PermissionError as exc:
                if getattr(exc,'winerror',None) not in (5,32,33) or attempt==9:
                    raise
                time.sleep(min(.5,.03*2**attempt))
    return manifest


def parser():
    cli=argparse.ArgumentParser(description=__doc__,allow_abbrev=False)
    sub=cli.add_subparsers(dest='action',required=True)
    p=sub.add_parser('preview',allow_abbrev=False)
    for k in (*w.r.src.short.INPUTS,'ready','checked','audit','source','out','paused','hardware','gmxlib'):
        p.add_argument('--'+k,required=k not in ('hardware','paused','gmxlib'),type=Path,action=w.r.prod.Once)
    p.add_argument('--gmx')
    p.set_defaults(maxh=None)
    sub.add_parser('verify',allow_abbrev=False).add_argument('--check',required=True,type=Path)
    return cli


def main(a):
    doc=verify(a.check) if a.action=='verify' else preview(a)
    print('P2.7.4 SYNTHETIC | 0 steps | synthetic handoff',doc['accepted'],'| physical analysis disabled')
    return 0 if a.action=='verify' or len(doc['accepted'])==2 else 2


if __name__=='__main__':
    try:
        sys.exit(main(parser().parse_args()))
    except Exception as ex:
        sys.exit('P2.7.4 REVIEW '+str(ex))

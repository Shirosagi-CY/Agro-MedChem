"""A disposable, explicitly synthetic endpoint pair. No physical restart files leave scratch."""
from pathlib import Path
import hashlib,gzip,copy
import numpy as np
import series263 as stream,structure263 as geom,frame253 as fr,static251 as chk
import static243 as ev,build262 as build,checkpoint262 as cp
from mw import require,read,sha,scratch,save


def fingerprint(payload):
    return hashlib.sha256(payload).hexdigest()


def atom_check(c,rows):
    require(len(rows)==42 and [int(r['member_row']) for r in rows]==list(range(1,43)),'Incomplete ligand')
    for r,source,pose in zip(rows,c.rows,c.p['rows']):
        for k in ('molecule','element','pose_id','atom','parent_row','parent_system','itp_row',
                  'system_row','dump_index','member_row','reference_row','resp2_e'):
            require(r[k]==source[k],'Mapped identity changed '+k)
        require(int(r['reference_row'])==pose['reference_row'] and int(r['system_row'])-1==int(r['dump_index'])
                and r['atom']==pose['atom'],'Original-to-member mismatch')
    require([r['atom'] for r in rows[27:29]]==['H28','H29'] and
        all(r['parent_system']==rows[8]['system_row'] for r in rows[27:29]) and
        [int(r['reference_row']) for r in rows[27:29]]==([28,29] if c.name=='R-Pyd' else [29,28]),
        'H28/H29 mapping')


def reconstruct(c,cfg,phase,energy,frame,source):
    start,end,dt,_,_=stream.grid(cfg,phase)
    require(energy['step']==frame['step']==end and energy['time_ps']==frame['time_ps']==round(end*dt,9),
            'Stale endpoint step or clock')
    cell=stream.validate(c,energy,phase,end,dt,start)
    ids,x,offset=stream.geometry(c,cfg,phase,end,cell,'normal')
    measured=geom.measure(c,ids,x,cell,c.probes+offset)
    for k,v in measured.items():
        require(v==frame[k] if isinstance(v,str) else abs(v-frame[k])<=1.e-6,
                'Terminal geometry differs from monitored frame '+k)
    # The P263 fixture only perturbs the solute. Complete its test solvent with
    # the known common translation. Never represent this as a saved trajectory.
    full=c.ref+offset
    full[:c.n]=x
    local=copy.copy(c)
    local.box=cell
    x=fr.whole(local,full)/10.
    # The velocity witness is derived separately from the zero-step readback.
    # No trajectory velocities were recorded by P263.
    dump=ev.archive(source/'dump.txt.gz')
    v=chk.vectors(dump,'v',len(x))
    require(cp.digest(v)==read(source/'checks.json')['compiled_v_sha256'],'Wrong compiled velocities')
    return x,v*1.003,cell/10


def check_pair(c,cfg,phase,raw,state,label):
    first,last,dt,_,_=stream.grid(cfg,phase)
    (x,v,cell),info=cp.parse(raw,len(c.ref),c.name,phase+'-END264',first,last,dt,'handoff',True)
    require(not info['outputs'] and int(cp.scalar(raw,'energy history flags'))==0,
            'Only the isolated end-state witness is permitted')
    expect,velocity,box=state
    require(label.startswith('TITLE\nSYNTHETIC P264 '+c.name+' '+phase+' '+str(last)+' TEST ONLY\nEND\n'),
            'Wrong G96 member or step')
    local=copy.copy(c)
    local.box=box*10
    xyz=fr.g96(label,local)/10
    require(np.max(abs(xyz-expect))<1e-8,'Labeled coordinate mismatch')
    delta=[cp.compare(a,b,k) for a,b,k in zip((x,v,cell),(xyz,velocity,box),('x','v','box'))]
    identity=build.identity(c,xyz,box)
    require(identity==build.identity(c,x,cell),'CPT identity differs from final G96')
    return dict(atom_count=len(x),step=last,time_ps=round(last*dt,9),box_nm=box.tolist(),identity=identity,
        max_dump_delta_x_nm=delta[0],max_dump_delta_v_nm_ps=delta[1],max_dump_delta_box_nm=delta[2],
        printed_X_sha256=info['x_sha256'],printed_V_sha256=info['v_sha256'])


def pair(c,cfg,phase,energy,frame,source,folder,tools,verify):
    state=reconstruct(c,cfg,phase,energy,frame,source)
    x,v,box=state
    _,last,dt,_,_=stream.grid(cfg,phase)
    title='SYNTHETIC P264 '+c.name+' '+phase+' '+str(last)+' TEST ONLY'
    text=build.g96(c,x,box,title)
    data=cp.synthetic(x,v,box,last,last*dt,c.name,phase+'-END264')
    file=folder/'test-end.g96.gz'
    path=folder/'test-cpt-dump.txt.gz'
    if verify:
        require(gzip.decompress(file.read_bytes())==text.encode('ascii'),'Changed endpoint G96')
        raw=ev.archive(path)
    else:
        file.write_bytes(gzip.compress(text.encode('ascii'),mtime=0))
        with scratch('witness264_') as tmp:
            f=tmp/'synthetic.cpt'
            f.write_bytes(data)
            cp.inspect_binary(f)
            raw,log=cp.dump(tools,tmp,'-cp',f)
            ev.archive(path,raw)
            save(folder/'dump.log',log)
    out=check_pair(c,cfg,phase,raw,state,text)
    return dict(out,member=c.name,phase=phase,check='TEST_PAIR_VERIFIED',synthetic=True,restartable=False,
        coordinate_source='RECONSTRUCTED_SYNTHETIC_GEOMETRY',velocity_source='ZERO_STEP_READBACK_X_1.003',
        test_g96_sha256=fingerprint(text.encode('ascii')),temporary_cpt_sha256=fingerprint(data),
        archived_cpt_dump=sha(path),source_zero_step_tpr_dump=sha(source/'dump.txt.gz'))


def gate(member,phase,stage_states,test,bindings,blockers):
    expected=('NVT','NPT') if phase=='NPT' else ('NVT','NPT1','NPT2','NPT3')
    require(tuple(stage_states)==expected and phase==expected[-1] and
        member in ('R-Pyd','S-Pyd'),'Wrong stage sequence or member')
    passed=all(v=='PASS' for v in stage_states.values())
    require((passed and test and test['member']==member and test['phase']==phase and test['synthetic']
             and test['check']=='TEST_PAIR_VERIFIED' and not test['restartable']) or (not passed and test is None),'Invalid preview handoff')
    reasons=list(dict.fromkeys(list(blockers)+['SYNTHETIC_INPUT','REAL_FINAL_G96_REQUIRED',
        'REAL_FINAL_CPT_REQUIRED','ACCEPTED_FORMAL_RUN_REQUIRED','PHYSICAL_EQUILIBRATION_UNVERIFIED']))
    if not passed:
        reasons.append('INCOMPLETE_OR_UNACCEPTED_STAGE')
    return dict(schema='agro-264-handoff-preview-1',mode='SYNTHETIC',member=member,phase=phase,
        stage_states=stage_states,endpoint=test,source=bindings,blockers=reasons,
        production_ready=False,may_prepare_production=False,real_checkpoint=None,real_coordinates=None,
        steps_executed=0,permit_execution=False,queued=False,
        formal_requirements=['reviewed RESP2(0.5) and matching topology/atom/index hashes',
        'accepted physical EM3 and complete unrestrained final NPT receipt, TPR, EDR, XTC, log',
        'same-step labeled G96 and complete CPT with velocities, cell and integrator history',
        'independent equilibrium and structure acceptance before any production preparation'])

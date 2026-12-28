"""Import and independently replay native equilibrium artifacts. No executor or queue access."""
from argparse import Namespace
from decimal import Decimal
from pathlib import Path
import re,shutil,hashlib,copy
import numpy as np
import formal262 as old,handoff262 as hand,checkpoint262 as cp,build262 as build
import native272 as native,structure263 as geom,source271 as src,protocol271 as protocol
import review252,prepare,states,static243 as ev,export252 as xp
from mw import read,save,require,sha,table,scratch
from poses import load_poses

FIELDS=(set(states.FIELDS)|{'em'})-{'gmx','gmxlib','amber_home'}
FILES=('input.tpr','eq.cpt','eq.log','eq.edr','eq.xtc','end.g96')
SCHEMA='agro-3abv-native-eq-272-1'


def load(cmd):
    raw=review252.strict_json(cmd.inputs)
    require(set(raw)=={'schema','member','route','paths','runs','seeds','protocol'} and
            raw['schema']==SCHEMA and raw['member'] in hand.NAMES and raw['route'] in ('standard','simple'),
            'Expected a native P2.7.2 input description')
    def path(v):
        require(isinstance(v,str) and v.strip(),'Missing input path')
        p=cmd.inputs.parent/v
        require(not p.is_symlink() and p.exists(),'Missing or linked source '+str(p))
        p=p.resolve()
        require(p!=cmd.out.resolve() and p not in cmd.out.resolve().parents,'Output overlaps native inputs')
        return p
    paths=raw['paths']
    require(FIELDS-{'charged'}<=set(paths)<=FIELDS,'Invalid native source fields')
    a=Namespace(**{k:path(paths[k]) if k in paths else None for k in FIELDS},
                member=raw['member'],gmx=cmd.gmx,gmxlib=cmd.gmxlib,amber_home=cmd.amber_home)
    cfg=review252.strict_json(path(raw['protocol']))
    phases=src.short.PHASES if raw['route']=='simple' else src.pt.PHASES
    require(cfg==(src.short.protocol() if raw['route']=='simple' else src.pt.validate(cfg)),
            'Wrong equilibrium scheme')
    require(set(raw['runs'])==set(phases),'Each phase needs an independent original output directory')
    runs={k:path(raw['runs'][k]) for k in phases}
    require(len(set(runs.values()))==len(phases),'Repeated input directory')
    for k in phases:
        first,last,dt,stride,xtc=native.stream.grid(cfg,k)
        require(first%xtc==0 and last%xtc==0,'Use aligned absolute frame boundaries')
    seeds=review252.strict_json(path(raw['seeds']))
    hand.validate_seeds(seeds)
    return a,raw['route'],cfg,seeds,runs


def fingerprints(folder):
    require(folder.is_dir() and not folder.is_symlink() and not any(folder.glob('eq.part*')),
            'Require one continuous output set without split parts')
    for k in FILES:
        p=folder/k
        require(p.is_file() and not p.is_symlink() and p.stat().st_size>0,'Missing or linked native file '+k)
    cp.inspect_binary(folder/'eq.cpt')
    return {k:sha(folder/k) for k in FILES}


def match_dump(actual,expected):
    require('inputrec:' in actual and actual.partition('inputrec:')[2]==expected.partition('inputrec:')[2],
            'Original equilibrium TPR differs from independent reconstruction')


def deviations(a,b):
    d=np.abs(a-b)
    i,j=np.unravel_index(int(np.argmax(d)),d.shape)
    return dict(maximum=float(d[i,j]),row=int(i+1),component=int(j+1))


def labeled(raw,c,state,step,t):
    lines=raw.splitlines()
    require(not re.search('SYNTHETIC|PREVIEW|POSITIONRED|VELOCITYRED',raw,re.I) and
            lines.count('TIMESTEP')<=1 and lines.count('VELOCITY')<=1,'Unlabeled or test G96')
    if 'TIMESTEP' in lines:
        tick=lines[lines.index('TIMESTEP')+1].split()
        require(len(tick)==2 and int(tick[0])==step and abs(float(tick[1])-t)<1e-5,'Stale G96 time')
    vals=np.array(lines[-2].split(),float)
    require(vals.shape==(9,),'Expected a complete triclinic box')
    cell=vals[[0,3,4,5,1,6,7,8,2]].reshape(3,3)
    cp.compare(cell,state[2],'labeled box')
    local=copy.copy(c)
    local.box=cell*10
    x=geom.fr.g96(raw,local)/10
    # GROMACS may make molecules whole for confout only. Compare the nearest
    # periodic image of the same labeled row without editing the source G96.
    images=np.rint((x-state[0])@np.linalg.inv(cell))
    aligned=x-images@cell
    cp.compare(aligned,state[0],'labeled coordinates',atol=3.e-6)
    final=(aligned,state[1],cell)
    delta=dict(x_nm=deviations(aligned,state[0]),box_nm=deviations(cell,state[2]),
               reimaged_rows=int(np.any(images,axis=1).sum()))
    if 'VELOCITY' in lines:
        a=lines.index('POSITION')+1
        b=lines.index('VELOCITY')+1
        n=len(c.ref)
        require(b==a+n+2 and lines[b+n]=='END' and all(
                lines[a+i][:24]==lines[b+i][:24] and len(lines[b+i])==69 for i in range(n)),
                'G96 velocity labels differ from the position ledger')
        v=np.array([[s[j:j+15] for j in (24,39,54)] for s in lines[b:b+n]],float)
        cp.compare(v,state[1],'G96 velocities')
        delta['v_nm_ps']=deviations(v,state[1])
    return final,delta


def checkpoint(ctx,folder,phase):
    c=ctx.c
    first,last,dt=build.times(ctx.cfg,phase)
    text,log=cp.dump(ctx.tools,folder,'-cp','eq.cpt')
    state,info=cp.parse(text,len(c.ref),c.name,phase,first,last,dt,'handoff',False)
    flags=int(cp.scalar(text,'state flags'))
    require(re.match(r'^2020\.6(?:-|$)',cp.scalar(text,'GROMACS version')) and
            int(cp.scalar(text,'checkpoint file version'))==21 and
            int(cp.scalar(text,'GROMACS double precision'))==0 and flags&64 and
            int(cp.scalar(text,'energy history flags'))>0 and int(cp.scalar(text,'ekin data flags'))>0,
            'Unsupported checkpoint or missing thermostat, kinetic or energy history')
    if ctx.cfg[phase]['pcoupl']=='Parrinello-Rahman':
        require(flags&8,'Missing barostat box velocities')
    require(not re.search(r'(?i)(?<!\w)(?:nan|[-+]?inf)(?!\w)',text),'Nonfinite checkpoint')
    cp.check_files(folder,info['outputs'])
    # GROMACS writes the final checkpoint before the final XTC/EDR records.
    # Validate its prefix above and independently decode the full files in observe().
    info['bytes_after_checkpoint']={k:(folder/k).stat().st_size-v['offset'] for k,v in info['outputs'].items()}
    info['v21_full_reader_recheck']='v21 full-reader validation' in log
    info['checkpoint_version']=21
    raw=(folder/'end.g96').read_text('ascii')
    final,delta=labeled(raw,c,state,last,last*dt)
    hand.check_box(ctx,final[2],phase)
    identity=build.identity(c,final[0],final[2])
    require(identity==build.identity(c,state[0],state[2]) and identity['cip']==c.resolved_cip
            and identity['parents']==len(c.hrows) and identity['orientation_count']==len(c.centers)
            and identity['c9_sign']==int(c.orientation[c.c9]),'Identity mismatch in archived state')
    ctx.start=raw
    return final,(folder/'eq.cpt').read_bytes(),dict(info,identity=identity,state_flags=flags,
               g96_comparison=delta,history_checked=True)


def replay(cmd,root):
    initial_hash=sha(cmd.inputs)
    a,route,cfg,seeds,runs=load(cmd)
    endpoint=old.origin(a)
    origin=old.binding(a,endpoint)
    tools=prepare.tools(a)
    gmx_hash=sha(Path(tools[0]))
    poses,_=load_poses(a.job)
    ctx=hand.origin(a,poses[a.member],cfg,seeds,tools,endpoint)
    c=geom.setup(ctx.c,read(a.repaired/'manifest.json')['box']['translation_nm'],src.short.balance.DEFAULT_KEYS)
    src.end.atom_check(c,c.rows)
    require(not ctx.synthetic and len(c.rows)==42 and all(r['charge_source']=='RESP2(0.5)' and
            r['mode']=='prepare' and Decimal(r['resp2_e']).is_finite() for r in c.rows),
            'Requires validated RESP2 in member order')
    # Measure changes relative to accepted EM3. Preserve the original absolute docking reference.
    c.ref=geom.fr.whole(c,ctx.em3*10)
    source=(ctx.em3,None,ctx.box)
    prior=None
    phases={}
    ready=True
    for phase,folder in runs.items():
        before=fingerprints(folder)
        with scratch('eq272_') as wd:
            stat,initial=build.assess(ctx,phase,wd,source,prior,False)
            actual,_=cp.dump(tools,folder,'-s','input.tpr')
            match_dump(actual,ev.archive(wd/'dump.txt.gz'))
            tpr_digest=hashlib.sha256(actual.partition('inputrec:')[2].encode()).hexdigest()
        source,prior,info=checkpoint(ctx,folder,phase)
        require(hashlib.sha256(prior).hexdigest()==before['eq.cpt'],'Changed checkpoint')
        energy,frames,decision=native.observe(ctx,phase,folder,initial,source)
        require(fingerprints(folder)==before,'Changed equilibrium outputs')
        phases[phase]=dict(files=before,compiled=stat,tpr_dump_sha256=tpr_digest,
            checkpoint=info,decision=decision)
        if root is not None:
            target=root/phase
            target.mkdir()
            table(target/'energy.csv',energy)
            table(target/'frames.csv',frames)
            save(target/'receipt.json',phases[phase])
        print(a.member,phase,decision['status'],decision['reasons'],flush=True)
        if decision['status']!='PASS':
            ready=False
            break
    terminal=list(runs)[-1]
    if ready:
        require(phase==terminal and not any(stat['position_restraints'].values()) and
            info['step']==stat['planned_last_step'] and stat['ligand_charge_source']=='RESP2(0.5)',
            'Wrong terminal phase or restraints')
    require(old.binding(a,endpoint)==origin and sha(cmd.inputs)==initial_hash and
            sha(Path(tools[0]))==gmx_hash and load(cmd)[1:]==(route,cfg,seeds,runs) and
            all(fingerprints(runs[k])==v['files'] for k,v in phases.items()),'Source changed during import')
    report=dict(member=c.name,route=route,terminal=terminal,origin=origin,input_description=initial_hash,
        gmx_sha256=gmx_hash,protocol=cfg,seeds=seeds,thresholds=native.rules.LIMITS,phases=phases,
        status='ACCEPTED_FOR_PREPARATION' if ready else decision['status'],may_prepare_production=ready)
    return report,ctx,source,prior,runs


def accepted(record,report):
    require(record['mode']=='IMPORTED' and record['may_prepare_production'] is True
        and report['may_prepare_production'] is True and record['handoff']==report
        and report['status']=='ACCEPTED_FOR_PREPARATION' and all(
        v['decision']['status']=='PASS' and not v['decision']['synthetic'] for v in report['phases'].values()),
        'Require successful independent replay of all native phases')


def parameters(ctx,timing):
    require(not ctx.synthetic,'No formal inputs from a synthetic system')
    params=protocol.parameters(ctx,timing)
    params.update(nsteps=timing['planned_steps'],define='')
    require(params['nsteps']>0 and params['gen-vel']=='no' and params['continuation']=='yes'
            and params['constraints']=='h-bonds' and params['init-step']==timing['initial_step'],
            'Unsafe production settings')
    return params


def stage(cmd,root,report,ctx,source,prior,runs,hardware):
    c=ctx.c
    final=report['terminal']
    last=report['phases'][final]
    timing=protocol.schedule(ctx.cfg,final,protocol.options(cmd,ctx.cfg['common']['dt_ps']))
    require(timing['initial_step']==last['checkpoint']['step'] and
            timing['initial_time_ps']==last['checkpoint']['time_ps'],'Unexpected CPT clock')
    plan=hardware(cmd,root,[(len(c.ref),timing['xtc_intervals']+1)])
    require(read(root/'device.json')['gmx']['sha256']==report['gmx_sha256'],'GROMACS binary changed')
    ctx.cfg=protocol.configure(ctx.cfg,final,timing)
    params=parameters(ctx,timing)
    ctx.production_gate=dict(accepted=True,member=c.name,params=dict(params),step=timing['initial_step'],
        cpt=last['files']['eq.cpt'],label=hashlib.sha256(ctx.start.encode('ascii')).hexdigest())
    folder=root/c.name/'PROD'
    folder.mkdir(parents=True)
    shutil.copytree(c.folder.parent/'receptor',root/'receptor')
    for f in ('ligand.itp','ligand_types.itp','index.ndx','system-map.csv.gz'):
        shutil.copyfile(c.folder/f,folder.parent/f)
    (folder/'prior.cpt').write_bytes(prior)
    bounds=(timing['initial_step'],timing['target_step'],timing['dt_ps'])
    stat,compiled=build.assess_stage(ctx,'PROD',folder,source,prior,False,params,bounds)
    require(stat['source']=='ACCEPTED_CPT' and stat['nsteps']==timing['planned_steps'] and
        stat['ligand_charge_source']=='RESP2(0.5)' and not any(stat['position_restraints'].values())
        and stat['h_constraints']==len(c.hrows) and all(stat[k]==v for k,v in last['checkpoint']['identity'].items())
        and stat['compiled_x_sha256']==last['checkpoint']['x_sha256'] and
        stat['compiled_v_sha256']==last['checkpoint']['v_sha256'] and
        stat['box_nm']==last['checkpoint']['box_nm'],'Production input differs from approved checkpoint')
    dump=ev.archive(folder/'dump.txt.gz')
    for k in ('nsteps','init-step','ld-seed',*timing['intervals_steps']):
        require(re.findall(r'(?m)^\s*'+k+r'\s*=\s*(-?\d+)\s*$',dump.partition('topology:')[0])==
            [str(params[k])],'Changed production step or seed '+k)
    top=ev.archive(folder/'expanded.txt.gz')
    mapping=xp.trace(c.p,c.rows,[Decimal(r['resp2_e']) for r in c.rows],ev.blocks(dump)[4],top,'prepare')
    src.end.atom_check(c,mapping)
    table(root/'atoms.csv',mapping)
    require((folder/'start.g96').read_text('ascii')==ctx.start and
            all(fingerprints(runs[k])==v['files'] for k,v in report['phases'].items()) and
            sha(Path(ctx.tools[0]))==report['gmx_sha256'],'Original outputs changed during preparation')
    save(root/'continuation.json',dict(phase='PROD',requires_cpi=True,
         checkpoint='prior.cpt',checkpoint_sha256=last['files']['eq.cpt'],separate_output='prod.cpt',
         append_equilibration=False,gen_vel=False,thermostat_continuity_verified_at_runtime=False,
         launch_authorized=False))
    return dict(mode='PREPARED',member=c.name,route=report['route'],formal_tpr=True,
                recommendation=plan['recommendation'],timing=timing,import_sha256=sha(cmd.accepted/'manifest.json'),
                tpr_sha256=sha(folder/'input.tpr'),checkpoint_sha256=last['files']['eq.cpt'],summary=stat)


def process(cmd,root,hardware):
    if cmd.action=='import':
        report,ctx,_,_,_=replay(cmd,root)
        save(root/'handoff.json',report)
        table(root/'atoms.csv',ctx.c.rows)
        return dict(mode='IMPORTED',handoff=report,formal_tpr=False,
                    may_prepare_production=report['may_prepare_production'])
    from readiness import verify as sealed
    record=sealed(cmd.accepted)
    require(record['mode']=='IMPORTED' and record['may_prepare_production'] is True,
            'Only a verified native import can feed production')
    report,ctx,source,prior,runs=replay(cmd,None)
    accepted(record,report)
    out=stage(cmd,root,report,ctx,source,prior,runs,hardware)
    require(sealed(cmd.accepted)==record,'Import changed during preparation')
    return out


def verify(root,doc):
    if doc['mode']=='IMPORTED':
        h=read(root/'handoff.json')
        require(h==doc['handoff'] and h['may_prepare_production']==doc['may_prepare_production']
            and not doc['formal_tpr'] and not list(root.rglob('*.tpr')),'Mismatched native manifest')
        end=src.short.PHASES if h['route']=='simple' else src.pt.PHASES
        require(tuple(h['phases'])==end[:len(h['phases'])] and h['terminal']==end[-1] and
                all(read(root/k/'receipt.json')==v for k,v in h['phases'].items()),'Invalid import receipts')
        if h['may_prepare_production']:
            require(tuple(h['phases'])==end,'Incomplete accepted phase set')
            accepted(doc,h)
    else:
        folder=root/doc['member']/'PROD'
        stat=read(folder/'checks.json')
        require(stat==doc['summary'] and doc['formal_tpr'] and sha(folder/'input.tpr')==doc['tpr_sha256']
                and sha(folder/'prior.cpt')==doc['checkpoint_sha256'] and stat['gen_vel']=='no'
                and stat['nsteps']==doc['timing']['planned_steps']>0 and stat['source']=='ACCEPTED_CPT'
                and stat['ligand_charge_source']=='RESP2(0.5)' and not any(stat['position_restraints'].values()),
                'Incorrect prepared input')

"""P2.6.2 seed policy, verified stage handoff and same-stage recovery. Never invokes mdrun."""
from pathlib import Path
from argparse import Namespace
import hashlib,shutil,secrets
import numpy as np
import build262 as build,checkpoint262 as cp,frame253 as fr,static243 as ev,static261 as audit
import protocol261 as pt,equilibrate as eq,minimize
from mw import require,save,read,sha,scratch

NAMES=('R-Pyd','S-Pyd')
SCHEMA='agro-3abv-state-262-1'
MAXSEED=2147483646


def seeds(a):
    result={n:{} for n in NAMES}
    used=set()
    for key,values in [('gen_seed',a.seed),('ld_seed',a.ld_seed)]:
        for choice in values:
            name,sep,num=choice.partition('=')
            require(sep and name in result and key not in result[name] and num.isascii() and num.isdigit()
                    and 0<int(num)<=MAXSEED and int(num) not in used,'Invalid or repeated seed '+choice)
            used.add(int(num))
            result[name][key]=int(num)
    for row in result.values():
        for k in ('gen_seed','ld_seed'):
            if k not in row:
                seed=secrets.randbelow(MAXSEED)+1
                while seed in used:
                    seed=secrets.randbelow(MAXSEED)+1
                used.add(seed)
                row[k]=seed
    return result


def validate_seeds(data):
    require(set(data)==set(NAMES) and all(set(y)=={'gen_seed','ld_seed'} for y in data.values()),
            'Incomplete seed record')
    all_values=[v for row in data.values() for v in row.values()]
    require(len(set(all_values))==4 and all(type(v) is int and 0<v<=MAXSEED for v in all_values),
            'Invalid or colliding seed register')


def origin(a,p,cfg,registry,tools,em3=None):
    c=fr.System(a,p)
    synthetic=em3 is None
    source=a.repaired/c.name
    box=c.box/10
    if synthetic:
        start=build.g96(c,c.ref/10,box,cp.LABEL+c.name+' | REPAIRED TEST INPUT ONLY')
    else:
        start=em3.read_text('ascii')
        require('SYNTHETIC' not in start and 'PREVIEW' not in start,'Nonphysical EM3 origin')
    x=fr.g96(start,c)/10
    build.identity(c,x,box)
    if synthetic:
        cp.compare(x,c.ref/10,'repaired origin')
    approved=read(a.stages/'protocol.json')['common']
    return Namespace(c=c,a=a,cfg=cfg,seeds=registry[c.name],tools=tools,synthetic=synthetic,
        em3=x,box=box,start=start,nonbonded=approved,baseline=audit.baseline(source/'static'),
        groups=audit.index_groups(c.folder/'index.ndx',c.sol,len(x)))


def recovery_copy(workspace,target,cpt,entries):
    # Preserve all originals, including a more recent partial write. Only copy
    # the validated prefix into a fresh directory.
    cp.check_files(workspace,entries)
    target.mkdir()
    shutil.copyfile(cpt,target/'eq.cpt')
    for name,info in entries.items():
        remaining=info['offset']
        with (workspace/name).open('rb') as src,(target/name).open('xb') as dst:
            while remaining:
                buf=src.read(min(remaining,1048576))
                require(buf,'Unexpected short output')
                dst.write(buf)
                remaining-=len(buf)
    cp.check_files(target,entries)
    require(sha(cpt)==sha(target/'eq.cpt'),'Checkpoint copy changed')


def bounds(ctx,phase):
    start,end,dt=build.times(ctx.cfg,phase)
    return start,end,dt


def check_box(ctx,box,phase):
    ratio=box[0,0]/ctx.box[0,0]
    require(ratio>0 and np.allclose(box,ctx.box*ratio,rtol=2.e-5,atol=1e-6),
            'Unexpected anisotropic deformation')
    if phase=='NVT':
        cp.compare(box,ctx.box,'fixed NVT box')


def test_checkpoint(ctx,phase,v0,folder,verify):
    # Deliberately change coordinates, velocities and (after NVT) box. Use an
    # incomplete last stage to exercise same-stage recovery only.
    i=pt.PHASES.index(phase)
    start,end,dt=bounds(ctx,phase)
    resume=phase=='NPT3'
    kind='resume' if resume else 'handoff'
    step=(start+end)//2 if resume else end
    xyz=ctx.em3+np.array([.001,-.0004,.0006])*(i+1)
    vel=v0*(1+.02*(i+1))
    cell=ctx.box*(1.,1.001,.999,1.002)[i]
    expected=(xyz,vel,cell)
    files={name:(cp.LABEL+ctx.c.name+' '+phase+' '+name).encode() for name in cp.OUTPUTS}
    binary=cp.synthetic(*expected,step,step*dt,ctx.c.name,phase,files)
    with scratch('cpt262_') as wd:
        f=wd/'eq.cpt'
        f.write_bytes(binary)
        cp.inspect_binary(f)
        for k,payload in files.items():
            (wd/k).write_bytes(payload+b' TEST TRAILING DATA')
        if not verify:
            text,err=cp.dump(ctx.tools,wd,'-cp',f)
            ev.archive(folder/'checkpoint.txt.gz',text)
            save(folder/'checkpoint.log',err)
        else:
            text=ev.archive(folder/'checkpoint.txt.gz')
        actual,info=cp.parse(text,len(xyz),ctx.c.name,phase,start,end,dt,kind,True)
        for value,want,label in zip(actual,expected,('coordinates','velocities','box')):
            cp.compare(value,want,label)
        check_box(ctx,actual[2],phase)
        cp.check_files(wd,info['outputs'])
        if resume:
            recovery_copy(wd,wd/'recovery',f,info['outputs'])
            require(all((wd/'recovery'/k).read_bytes()==v and (wd/k).stat().st_size>len(v)
                        for k,v in files.items()),'Recovery altered source or copied trailing bytes')
        identity=build.identity(ctx.c,actual[0],actual[2])
        summary=dict(info,stage=phase,member=ctx.c.name,kind=kind,synthetic=True,
            cpt_sha256=sha(f),identity=identity,restartable=False,mdrun=False,
            prefix_recovery_test=resume,remaining_planned_steps=end-step,physical_endpoint=False)
        eq.emit(folder,'checkpoint.json',summary,verify)
        return actual,binary,summary


def preview(a,root,cfg,registry,tools,poses,verify):
    data={}
    tab=[]
    for name,p in poses.items():
        ctx=origin(a,p,cfg,registry,tools)
        member=root/name
        if not verify:
            member.mkdir()
        data[name]={}
        source=(ctx.em3,None,ctx.box)
        prior=None
        eq.emit(member,'origin.json',dict(mode='SYNTHETIC',original_gro=sha(a.repaired/name/'ionized.gro'),
            reconstructed_test_g96=hashlib.sha256(ctx.start.encode('ascii')).hexdigest(),real_em3=False,
            coordinates_nm=cp.digest(ctx.em3)),verify)
        for phase in pt.PHASES:
            folder=member/phase
            if not verify:
                folder.mkdir()
            stat,state=build.assess(ctx,phase,folder,source,prior,verify)
            if phase=='NVT':
                v0=state[1]
            else:
                require(not np.allclose(state[0],ctx.em3) and not np.allclose(state[1],v0),
                        'GROMACS did not use the test state')
            source,prior,summary=test_checkpoint(ctx,phase,v0,folder,verify)
            data[name][phase]=dict(stat,fixture_step=summary['step'],test_type=summary['kind'])
            tab.append({k:data[name][phase][k] for k in ('molecule','phase','source','init_step','planned_last_step',
                'dt_ps','nsteps','steps_executed','temperature_K','gen_vel','gen_seed','ld_seed','continuation',
                'pcoupl','tau_p_ps','import_rows','max_dump_delta_x_nm','max_dump_delta_v_nm_ps',
                'max_dump_delta_box_nm','fixture_step','test_type')})
            print(name,phase,'TEST_PASS',stat['source'],summary['kind'],summary['step'],'ZERO STEPS',flush=True)
    require(len({v['NVT']['compiled_v_sha256'] for v in data.values()})==len(data),'Shared initial velocities')
    eq.emit(root,'summary.csv',tab,verify)
    for k in ('ligand-map.csv','hydrogens.csv'):
        eq.copy(a.templates/k,root/k,verify)
    return data


def approved_endpoint(batch,em,prepared,name):
    require(batch['mode']=='FORMAL' and batch['plan']['mode']=='FORMAL' and batch['mdrun']
            and batch['plan']['prepared_sha256']==sha(prepared/'manifest.json'),'Unverified EM lineage')
    status=batch['members'][name]
    require(status['state']=='ACCEPTED' and status['physical_convergence'] and not status['final_restrained']
            and status['may_prepare_equilibration'] and status['accepted_endpoint'],'No accepted unrestrained EM3')
    end=em/status['accepted_endpoint']
    require(end.name=='end.g96' and end.resolve().parents[1]==(em/name/'EM3').resolve() and
            not end.is_symlink(),'Unexpected member or endpoint')
    record=minimize.verify_files(end.parent)
    b=record['binding']
    require(record['passed'] and b['mode']=='FORMAL' and b['molecule']==name and b['stage']=='EM3'
            and not sum(b['restraint_counts'].values()) and record['log']['meets_criterion'] and
            record['frame']['geometry_ok'] and record['frame']['level']!='PAUSE' and
            record['files']['end.g96']==sha(end),'Invalid EM3 acceptance')
    return end

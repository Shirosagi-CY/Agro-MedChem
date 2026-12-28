"""State-aware grompp and independent readback. This module cannot run a simulation."""
from decimal import Decimal
import copy,shutil,re
import numpy as np
import equilibrate as eq,protocol261 as pt,static261 as audit,static251 as chk,static243 as ev
import frame253 as fr,export252 as xp,checkpoint262 as cp,protocol251 as old,receptor24 as rec
from mw import require,save,read,sha,scratch
from poses import validate_xyz
from stereo_map import labels,stereo,placed


def times(cfg,stage):
    dt=cfg['common']['dt_ps']
    first=0
    for k in (('NVT','NPT') if 'NPT' in cfg else pt.PHASES):
        n=pt.steps(cfg[k]['duration_ps'],dt)
        if k==stage:
            return first,first+n,dt
        first+=n
    raise ValueError('Unknown stage')


def settings(cfg,nonbonded,phase,seeds,synthetic):
    first,last,dt=times(cfg,phase)
    params=pt.parameters(cfg,phase,nonbonded)
    params.update({'init-step':first,'tinit':0,'ld-seed':seeds['ld_seed']})
    if phase=='NVT':
        params.update({'gen-vel':'yes','gen-temp':cfg['common']['temperature_K'],'gen-seed':seeds['gen_seed']})
    if not synthetic:
        params['define']=' '.join(params['define'].split()[1:])
        params['nsteps']=last-first
    require((phase=='NVT')==(params['gen-vel']=='yes')==(params['continuation']=='no'),
            'Velocity generation only on fresh NVT')
    return params


def g96(c,x,box,title):
    require(x.shape==c.ref.shape and np.isfinite(x).all(),'Invalid G96 input coordinates')
    rows=['TITLE',title,'END','POSITION']
    for i,(line,coords) in enumerate(zip(c.lines,x),1):
        rows.append(f'{int(line[:5]):5} {line[5:10].strip():5} {line[10:15].strip():5}{i:7}'+
                    ''.join(f'{q:15.9f}' for q in coords))
    vals=box.ravel()[[0,4,8,1,2,3,5,6,7]]
    return '\n'.join(rows+['END','BOX',''.join(f'{q:15.9f}' for q in vals),'END',''])


def identity(c,xyz,box):
    local=copy.copy(c)
    local.box=box*10
    whole=fr.whole(local,xyz*10)
    lig=whole[c.ids]
    validate_xyz(c.p['mol'],lig)
    cip=labels(stereo(placed(c.p['mol'],lig)))
    require(cip==labels(c.p['mol']),'CIP changed')
    cov,issues,orient,_=fr.qc.bonded(c.parts,whole,c.sol,c.names,c.ref)
    for r in issues:
        if r['metric']=='bond_A':
            require(all(c.sol[int(j)-1]['element']!='H' for j in r['rows'].split('-')),
                    'Check covalent hydrogen assignment at global rows '+r['rows'])
    water=fr.qc.water_geometry(c.parts,whole,c.n,c.k,c.nw)
    require(not water['flagged_waters'],'Check water geometry and hydrogen assignment')
    c9=next(r for r in orient if r['system_row']==int(c.rows[8]['system_row']))
    return dict(cip=cip,parents=cov['hydrogen_parents'],orientation_count=len(orient),
                c9_sign=int(np.sign(c9['final_volume6_A3'])),H28_H29_reference=[int(r['reference_row']) for r in c.rows[27:29]])


def mdp_name(phase,synthetic=True):
    if phase=='PROD' and not synthetic:
        return 'production.mdp'
    return 'production.preview.mdp' if phase=='PROD' else 'state.mdp'


def files(ctx,phase,params):
    c=ctx.c
    sel=old.selections(c.sol,ctx.cfg[phase])
    out,_,_=pt.files(ctx.a.repaired/c.name,ctx.cfg,phase,ctx.nonbonded,sel)
    del out['planned.mdp.in'],out['preview.mdp']
    if not ctx.synthetic:
        require(all(r['mode']=='prepare' and r['charge_source']=='RESP2(0.5)' and r['resp2_e']
                    for r in c.rows),'No formal build without genuine charges')
        with scratch('top262_') as work:
            for key,value in out.items():
                save(work/key,value)
            out=xp.topology(work/'stage.top',work,'prepare',phase)
            out['stage.top']=out.pop('topol.top')
            version='P2.7.2' if phase=='PROD' else 'P2.6.2'
            out={k:v.replace('; P2.5.2 | EM1 PREPARED','; '+version+' | '+phase+' PREPARED') for k,v in out.items()}
        require(not any('AGRO_' in v or 'PREVIEW' in v for v in out.values()),'Legacy marker in formal export')
    title='SYNTHETIC | ZERO STEPS' if ctx.synthetic else 'FORMAL INPUT ONLY'
    version=('P2.7.1' if ctx.synthetic else 'P2.7.2') if phase=='PROD' else 'P2.6.2'
    out[mdp_name(phase,ctx.synthetic)]='; '+version+' | '+title+' | '+phase+'\n'+''.join(f'{k:<24} = {v}\n' for k,v in params.items())
    return sel,out


def stage_inputs(ctx,phase,params,prior):
    first=phase=='NVT'
    require(first==(prior is None),'Missing or unexpected preceding checkpoint')
    sel,inputs=files(ctx,phase,params)
    cmd=['grompp','-f',mdp_name(phase,ctx.synthetic),'-p','stage.top','-c','start.g96','-n','../index.ndx',
         '-pp','expanded.top','-po','effective.mdp','-o','input.tpr']
    if not first:
        cmd+=['-t','prior.cpt']
    if any(sel.values()):
        cmd+=['-r','reference.g96']
    return sel,inputs,cmd


def compile_stage(ctx,phase,params,source,prior,folder=None):
    c=ctx.c
    if phase=='PROD':
        require(params['gen-vel']=='no' and 'gen-seed' not in params and params['continuation']=='yes'
                and prior is not None,'Missing continuing production state')
        if ctx.synthetic:
            require(params['nsteps']==0 and params['define']=='-DAGRO_P24_PREVIEW',
                    'Production preview accepts protected zero-step tests only')
        else:
            import hashlib
            gate=getattr(ctx,'production_gate',{})
            require(gate.get('accepted') is True and gate['member']==c.name and params==gate['params']
                and params['define']=='' and gate['step']==params['init-step']
                and gate['cpt']==hashlib.sha256(prior).hexdigest()
                and gate['label']==hashlib.sha256(ctx.start.encode('ascii')).hexdigest(),
                'Production requires an independently replayed P2.7.2 handoff')
    first=phase=='NVT'
    _,inputs,cmd=stage_inputs(ctx,phase,params,prior)
    require((ctx.synthetic and params['nsteps']==0 and '-DAGRO_P24_PREVIEW' in params['define']) or
            (not ctx.synthetic and params['nsteps']>0 and 'AGRO_' not in params['define']),
            'Invalid mode or compiled length')
    with scratch('state262_') as tmp:
        wd=tmp/'member'/'stage'
        wd.mkdir(parents=True)
        origin=ctx.a.repaired/c.name if ctx.synthetic else c.folder
        shutil.copytree(origin.parent/'receptor',tmp/'receptor')
        for k in ('ligand.itp','ligand_types.itp','index.ndx'):
            shutil.copyfile(origin/k,wd.parent/k)
        for k,data in inputs.items():
            save(wd/k,data)
        save(wd/'start.g96',ctx.start)
        if not first:
            (wd/'prior.cpt').write_bytes(prior)
            cp.inspect_binary(wd/'prior.cpt')
        if '-r' in cmd:
            ref=ctx.em3@np.linalg.inv(ctx.box)@source[2]
            save(wd/'reference.g96',g96(c,ref,source[2],'P262 scaled reference '+c.name))
        log=rec.execute(*ctx.tools,cmd,wd)
        ev.check_log(log,0)
        dumped,err=cp.dump(ctx.tools,wd,'-s','input.tpr')
        if folder is not None:
            save(folder/'grompp.log',log)
            save(folder/'dump.log',err)
            save(folder/'effective.mdp',(wd/'effective.mdp').read_text('utf8'))
            ev.archive(folder/'dump.txt.gz',dumped)
            ev.archive(folder/'expanded.txt.gz',(wd/'expanded.top').read_text('utf8'))
            if not ctx.synthetic:
                shutil.copyfile(wd/'input.tpr',folder/'input.tpr')
                for file in ('reference.g96','start.g96'):
                    if (wd/file).is_file():
                        shutil.copyfile(wd/file,folder/file)
        return dumped


def assess(ctx,phase,folder,source,prior,verify):
    params=settings(ctx.cfg,ctx.nonbonded,phase,ctx.seeds,ctx.synthetic)
    return assess_stage(ctx,phase,folder,source,prior,verify,params,times(ctx.cfg,phase))


def assess_stage(ctx,phase,folder,source,prior,verify,params,bounds):
    c=ctx.c
    sel,inputs,cmd=stage_inputs(ctx,phase,params,prior)
    for k,v in inputs.items():
        eq.emit(folder,k,v,verify)
    eq.emit(folder,'commands.json',dict(grompp=cmd,dump=['dump','-s','input.tpr'],
        temporary_binary=ctx.synthetic,checkpoint_as_input=prior is not None,mdrun=False),verify)
    if not verify:
        text=compile_stage(ctx,phase,params,source,prior,folder)
    else:
        text=ev.archive(folder/'dump.txt.gz')
    log=(folder/'grompp.log').read_text('utf8')
    ev.check_log(log,0)
    command=log.partition('Command line:')[2].strip().splitlines()[0]
    require(' '.join(cmd) in command and '-maxwarn' not in command and
            ('-t prior.cpt' in command)==(phase!='NVT') and ('-r reference.g96' in command)==any(sel.values()),
            'Invalid compiler invocation')
    parts=ev.blocks(text)
    audit.method((folder/'effective.mdp').read_text('utf8'),parts[0],params,state_input=True)
    ff=chk.functions(parts[0])
    top=ev.archive(folder/'expanded.txt.gz')
    if not ctx.synthetic:
        title=' '+phase+' PREPARED\n'
        require(top.count(title)==1,'Wrong approved phase title')
        top=top.replace(title,' ionized preview\n')
    signature,pos=chk.expanded_data(top)
    require(signature==ctx.baseline['expanded'] and audit.common(parts,ff)==ctx.baseline['other'],
            'Changed system or interactions')
    groups=audit.membership(parts[-1],ctx.groups)
    pairs=audit.conversion(parts,ff,ctx.baseline['bonds'],c.sol)
    values=[Decimal(r['resp2_e'] or '0') for r in c.rows]
    ev.charge_readback(parts[4],values)
    x,v,box=[chk.vectors(parts[-1],k,n) for k,n in [('x',len(c.ref)),('v',len(c.ref)),('box',3)]]
    reference=ctx.em3@np.linalg.inv(ctx.box)@source[2]
    scaled=params.get('refcoord-scaling')=='all'
    counts=chk.restraints(parts,ff,pos,sel,c.sol,reference if scaled else x,source[2] if scaled else None)
    dx=cp.compare(x,source[0],'coordinate')
    db=cp.compare(box,source[2],'box')
    require(np.all(np.max(abs(v),axis=1)>0) and np.max(abs(v))<1000,'Missing, invalid or zero velocities')
    dv=None
    if phase!='NVT':
        dv=cp.compare(v,source[1],'velocity')
    check=identity(c,x,box)
    first,last,dt=bounds
    stat=dict(phase=phase,molecule=c.name,source='TEST_G96' if phase=='NVT' and ctx.synthetic else
        'ACCEPTED_EM3' if phase=='NVT' else 'TEST_CPT' if ctx.synthetic else 'ACCEPTED_CPT',
        init_step=first,planned_last_step=last,dt_ps=dt,nsteps=params['nsteps'],steps_executed=0,
        temperature_K=ctx.cfg['common']['temperature_K'],ld_seed=params['ld-seed'],gen_seed=params.get('gen-seed'),
        gen_vel=params['gen-vel'],continuation=params['continuation'],pcoupl=params['pcoupl'],
        tau_p_ps=params.get('tau-p'),position_restraints=counts,thermostat=groups,h_constraints=len(pairs),
        compiled_x_sha256=cp.digest(x),compiled_v_sha256=cp.digest(v),box_nm=box.tolist(),
        max_dump_delta_x_nm=dx,max_dump_delta_v_nm_ps=dv,max_dump_delta_box_nm=db,
        import_rows=len(x),ligand_charge_source=c.rows[0]['charge_source'],
        ligand_mapping_sha256=sha(ctx.a.prepared/'charge-map.csv'),**check)
    if ctx.synthetic and phase=='NVT':
        if not verify:
            repeat={}
            for label,seed in [('same',params['gen-seed']),('different',params['gen-seed']%2147483646+1)]:
                alt=dict(params)
                alt['gen-seed']=seed
                probe=compile_stage(ctx,phase,alt,source,prior)
                xyz=chk.vectors(probe,'x',len(x))
                velocities=chk.vectors(probe,'v',len(x))
                require(np.array_equal(xyz,x),'Changing seed moved coordinates')
                repeat[label]=dict(gen_seed=seed,velocity_sha256=cp.digest(velocities))
            save(folder/'seed-replay.json',repeat)
        repeat=read(folder/'seed-replay.json')
        require(repeat['same']['gen_seed']==params['gen-seed'] and
            repeat['different']['gen_seed']==params['gen-seed']%2147483646+1 and
            repeat['same']['velocity_sha256']==cp.digest(v)!=repeat['different']['velocity_sha256'],
            'NVT seed replay or separation failed')
        stat['seed_check']='SAME_MATCH_DIFFERENT_DISTINCT'
    eq.emit(folder,'checks.json',stat,verify)
    return stat,(x,v,box)

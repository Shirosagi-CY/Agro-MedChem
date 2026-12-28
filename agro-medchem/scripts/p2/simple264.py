"""Optional 100 ps NVT -> 100 ps NPT. Protected zero-step compilation and synthetic signals only."""
from pathlib import Path
from argparse import ArgumentParser
from types import SimpleNamespace
import sys,json,shutil
import numpy as np
import states,prepare,minimize,build262 as build,handoff262 as hand,protocol261 as pt
import series263 as stream,structure263 as geom,watch263 as watch,rules263 as rules
import balance,relay263 as relay,equilibrate as eq
from poses import load_poses,csvrows
from mw import require,read,sha,save

SCHEMA='agro-3abv-simple-264-1'
PHASES=('NVT','NPT')
INPUTS=('job','dry','repaired','stages','prepared')


def protocol():
    return dict(common=dict(pt.DEFAULTS['common']),
        NVT=dict(pt.DEFAULTS['NVT']),NPT=dict(pt.DEFAULTS['NPT3'],duration_ps=100.))


def config(phase):
    require(phase in PHASES,'Invalid two-stage phase')
    return protocol()


def manifest_ids(a):
    return {k:sha(getattr(a,k)/('job.json' if k=='job' else 'manifest.json')) for k in INPUTS}


def inputs(a):
    ids=manifest_ids(a)
    dry,repair,stage,prep=[minimize.verify_files(getattr(a,k)) for k in INPUTS[1:]]
    require(dry['mode']=='3ABV BCD dry preview' and dry['inputs']==repair['inputs']==stage['inputs']
        and dry['inputs']['job_sha256']==ids['job'] and prep['mode']=='preview'
        and prep['stages_sha256']==ids['stages'] and stage['repaired_sha256']==ids['repaired']
        and not any(prep[k] for k in ('formal_topology','mdrun','steps_executed','simulation_ready')),
        'Expected matching protected 3ABV inputs')
    poses,_=load_poses(a.job)
    require(tuple(poses)==hand.NAMES,'Use the two Pyd members')
    ctx=SimpleNamespace(a=a,hashes=ids,systems={},cfg=protocol(),prepared=prep)
    for name,p in poses.items():
        c=geom.setup(geom.fr.System(a,p),repair['box']['translation_nm'],balance.DEFAULT_KEYS)
        require(sha(c.folder/'original-pose.sdf')==sha(p['source']/'pose.sdf') and
            sha(c.folder/'original-atoms.csv')==sha(p['source']/'atoms.csv') and
            all(int(r['reference_row'])==u['reference_row'] and int(r['member_row'])==u['member_row']
                and int(r['system_row'])==int(r['dump_index'])+1 and r['atom']==u['atom']
                and r['pose_id']==p['pose_id'] and r['mode']=='preview' and
                (r['element']!='H' or int(r['parent_row'])==u['parent_row'])
                for r,u in zip(c.rows,p['rows'])),'Original docking identity or charge mapping changed')
        ctx.systems[name]=c
    return ctx


def plan(ctx,seeds,seed,case):
    hand.validate_seeds(seeds)
    require(type(seed) is int and 0<seed<2147483647 and case in ('normal','spike','drift'),'Fixture options')
    return dict(route='simple',mode='SYNTHETIC',inputs=ctx.hashes,protocol=ctx.cfg,case=case,
        seeds=seeds,fixture_seed=seed,thresholds=rules.LIMITS,stages=list(PHASES),members=list(hand.NAMES),
        parallelism=1,blocking=list(ctx.prepared['blockers'])+['REAL_UNRESTRAINED_EM3_REQUIRED'],
        timing={k:dict(zip(('first','last','dt_ps','energy_stride','frame_stride'),stream.grid(config(k),k)))
            for k in PHASES},**watch.FLAGS)


def signals(c,p,phase):
    cfg=config(phase)
    start,end,dt,stride,xtc=stream.grid(cfg,phase)
    energies,frames=[],[]
    case=p['case'] if phase=='NPT' and c.name==hand.NAMES[0] else 'normal'
    for i,r in enumerate(stream.thermo(c,cfg,phase,'density' if case=='drift' else 'normal',p['fixture_seed'])):
        if case=='spike' and i==599:
            r['pressure_bar']+=1300
        expected=start+(i+1)*stride
        box=stream.validate(c,r,phase,expected,dt,start)
        energies.append(r)
        if (expected-start)%xtc==0:
            f=stream.frame(c,cfg,phase,expected,box,'normal')
            frames.append(dict(stream.clock(cfg,phase,expected),**f))
    require(energies[-1]['step']==frames[-1]['step']==end,'Missing endpoint')
    analysis=rules.decide(phase,energies,frames,cfg,p['thresholds'])
    return energies,frames,analysis


def write_design(ctx,phase,folder,verify):
    params=build.settings(ctx.cfg,ctx.nonbonded,phase,ctx.seeds,True)
    first,last,dt=build.times(ctx.cfg,phase)
    # A commented specification with no runnable positive-length input.
    params['nsteps']=last-first
    params['define']=' '.join(params['define'].split()[1:])
    text='; DESIGN ONLY | P2.6.4 | '+phase+' | requires approved real upstream\n'
    text+=''.join('; '+k+' = '+str(v)+'\n' for k,v in params.items())
    eq.emit(folder,'design.mdp.in',text,verify)


def batch(ctx,plan_data,root,verify=False):
    a=ctx.a
    p=plan_data
    require(p==plan(ctx,p['seeds'],p['fixture_seed'],p['case']),'Changed simple protocol')
    tools=None if verify else prepare.tools(a)
    if not verify:
        root.mkdir(parents=True)
    eq.emit(root,'queue.json',p,verify)
    eq.copy(a.prepared/'charge-map.csv',root/'ligand-map.csv',verify)
    eq.copy(a.stages/'alignment.ndx',root/'alignment.ndx',verify)
    rows=csvrows(root/'ligand-map.csv')
    eq.emit(root,'hydrogens.csv',[r for r in rows if r['element']=='H'],verify)
    results,events,summary={},{},[]
    for name,c in ctx.systems.items():
        s=hand.origin(a,c.p,config('NVT'),p['seeds'],tools)
        source=(s.em3,None,s.box)
        prior=None
        events[name]=[]
        for phase in PHASES:
            folder=root/name/phase
            if not verify:
                folder.mkdir(parents=True)
            s.cfg=config(phase)
            write_design(s,phase,folder,verify)
            info,state=build.assess(s,phase,folder,source,prior,verify)
            first,end,dt,stride,xtc=stream.grid(s.cfg,phase)
            require(info['nsteps']==0 and info['init_step']==first and info['planned_last_step']==end
                    and bool(sum(info['position_restraints'].values()))==(phase=='NVT'),'Wrong phase')
            if phase=='NVT':
                source,prior,token=hand.test_checkpoint(s,phase,state[1],folder,verify)
            else:
                require(first==token['step'] and info['compiled_v_sha256']==token['v_sha256'] and
                        info['compiled_x_sha256']==token['x_sha256'] and info['box_nm']==token['box_nm'],
                        'Lost NVT state')
            energy,frames,d=signals(c,p,phase)
            eq.emit(folder,'energy.csv',energy,verify)
            eq.emit(folder,'frames.csv',frames,verify)
            eq.emit(folder,'blocks.csv',watch.blocks(d),verify)
            eq.emit(folder,'decision.json',d,verify)
            record=dict(mode='SYNTHETIC',phase=phase,member=name,status=d['status'],pcoupl=info['pcoupl'],
                energy_samples=len(energy),coordinate_samples=len(frames),last_step=end,
                template=sha(folder/'state.mdp'),seed=p['seeds'][name],steps_executed=0,mdrun=False)
            eq.emit(folder,'run.json',record,verify)
            row=balance.row(name,phase,d,record)
            row['peak_ligand_A']=max(f['ligand_A'] for f in frames)
            summary.append(row)
            events[name].append(dict(phase=phase,result=d['status'],first=first,last=end))
            results[name]=d['status']
            print(name,phase,d['status'],d['reasons'],len(energy),len(frames),'synthetic, 0 steps',flush=True)
            del energy,frames
            if d['status']!='PASS':
                break
    eq.emit(root,'summary.csv',summary,verify)
    require(manifest_ids(a)==ctx.hashes,'Source changed')
    record=dict(schema=SCHEMA,queue=p,events=events,members=results,mode='SYNTHETIC',
        status='TEST_PASS' if set(results.values())=={'PASS'} else 'HOLD',**watch.FLAGS)
    if verify:
        old=minimize.verify_files(root)
        require(dict(record,files=old['files'])==old,'Bad replay')
        return old
    return minimize.publish(root,record)


def new_dir(a):
    out=a.out.resolve()
    require(not out.exists() and not a.out.is_symlink(),'Use a fresh destination')
    for k,v in vars(a).items():
        if k!='out' and isinstance(v,Path):
            src=(v.parent if k=='job' else v).resolve()
            require(src!=out and out not in src.parents and src not in out.parents,'Output overlaps source')
    return out


def parser():
    cli=ArgumentParser(description=__doc__,allow_abbrev=False)
    sub=cli.add_subparsers(dest='action',required=True)
    for k in ('plan','preview','verify'):
        p=sub.add_parser(k,allow_abbrev=False)
        for key in INPUTS:
            p.add_argument('--'+key,type=Path,required=True)
        if k=='verify':
            p.add_argument('--check',type=Path,required=True)
        else:
            p.add_argument('--case',choices=('normal','spike','drift'),default='normal')
            p.add_argument('--fixture-seed',type=int,default=264)
            for key in ('seed','ld-seed'):
                p.add_argument('--'+key,action='append',default=[])
        if k=='preview':
            p.add_argument('--out',type=Path,required=True)
            p.add_argument('--gmx')
            p.add_argument('--gmxlib',type=Path)
    return cli


def run(a):
    ctx=inputs(a)
    if a.action=='verify':
        batch(ctx,minimize.verify_files(a.check)['queue'],a.check,True)
        return 0
    info=plan(ctx,hand.seeds(a),a.fixture_seed,a.case)
    if a.action=='plan':
        print(json.dumps(info,indent=2))
        return 0
    result=batch(ctx,info,new_dir(a))
    return int(result['status']!='TEST_PASS')


if __name__=='__main__':
    try:
        sys.exit(run(parser().parse_args()))
    except Exception as exc:
        sys.exit('P2.6.4 REVIEW: '+str(exc))

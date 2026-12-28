"""P2.6.2. Dry state transfer, verified EM3 preparation and restart staging. No execution."""
from pathlib import Path
from argparse import ArgumentParser,Namespace
import sys,time,tempfile
import equilibrate as eq,protocol261 as pt,prepare,handoff262 as hand,minimize
from mw import require,read,save,sha
from poses import load_poses

FIELDS=('job','pdb','previous','draft','probe','dry','wet','audit','repaired','stages','prepared',
        'analysis','charged','amber_home','gmxlib','gmx','review')


def templates(a):
    args=Namespace(**{k:getattr(a,k) for k in FIELDS},action='verify',check=a.templates,em_preview=a.em_preview)
    eq.run(args)
    doc=read(a.templates/'manifest.json')
    require(doc['schema']==eq.SCHEMA and doc['static_only'] and not doc['mdrun']
            and doc['prepared_sha256']==sha(a.prepared/'manifest.json'),'Unexpected source templates')
    return pt.validate(doc['protocol'])


def dry(a,root,verify):
    if verify:
        old=minimize.verify_files(root)
        require(old['schema']==hand.SCHEMA and old['mode']=='SYNTHETIC' and
                old['templates_sha256']==sha(a.templates/'manifest.json'),'Wrong verification inputs')
        registry=read(root/'seeds.json')
    else:
        registry=hand.seeds(a)
    hand.validate_seeds(registry)
    cfg=templates(a)
    eq.emit(root,'seeds.json',registry,verify)
    eq.emit(root,'protocol.json',cfg,verify)
    poses,_=load_poses(a.job)
    require(tuple(poses)==hand.NAMES,'Expected paired Pyd tasks')
    data=hand.preview(a,root,cfg,registry,None if verify else prepare.tools(a),poses,verify)
    require(not any(p.suffix.lower() in ('.cpt','.trr','.xtc','.edr','.tpr','.chk','.g96') for p in root.rglob('*')),
            'Unexpected retained simulation artifact')
    status=dict(schema=hand.SCHEMA,mode='SYNTHETIC',test='PASS',physical_em3=False,
        initial_velocities_generated_by_grompp=True,checkpoint_readback_test=True,
        restart_preflight_test=True,actual_restart=False,formal_tpr=False,steps_executed=0,
        energy_evaluated=False,mdrun=False,gaussian=False,queued=False,simulation_ready=False,
        blockers=read(a.templates/'readiness.json')['blockers'])
    eq.emit(root,'readiness.json',status,verify)
    report=dict(status,members=data,seeds=registry,templates_sha256=sha(a.templates/'manifest.json'))
    if verify:
        require(dict(report,files=old['files'])==old,'Replayed state record differs')
    else:
        minimize.publish(root,report)


def run(a):
    if a.action=='verify':
        dry(a,a.check,True)
    else:
        target=a.out.resolve()
        require(not target.exists() and not a.out.is_symlink(),'Use a new destination')
        for key,path in vars(a).items():
            if key!='out' and isinstance(path,Path):
                path=(path.parent if key=='job' else path).resolve()
                require(target!=path and target not in path.parents and path not in target.parents,
                        'Keep output separate from source files')
        target.parent.mkdir(parents=True,exist_ok=True)
        with tempfile.TemporaryDirectory(prefix='prepare262_',dir=str(target.parent)) as wd:
            root=Path(wd)/'new'
            root.mkdir()
            if a.action=='preview':
                dry(a,root,False)
            else:
                import formal262
                formal262.stage(a,root)
            for i in range(9):
                try:
                    require(not target.exists(),'Destination appeared during preparation')
                    root.rename(target)
                    break
                except OSError as exc:
                    if getattr(exc,'winerror',None) not in (5,32) or i==8:
                        raise
                    time.sleep(.05*2**i)
    print('P2.6.2',a.action,'PASS','NO EM, MD OR QUEUE',flush=True)


def parser():
    cli=ArgumentParser(description=__doc__,allow_abbrev=False)
    sub=cli.add_subparsers(dest='action',required=True)
    for action in ('preview','verify','prepare','advance','recover'):
        cmd=sub.add_parser(action,allow_abbrev=False)
        formal=action in ('prepare','advance','recover')
        cmd.set_defaults(review=None)
        for k in ('job','pdb','draft','probe','dry','wet','audit','repaired','stages','prepared'):
            cmd.add_argument('--'+k,type=Path,required=True)
        cmd.add_argument('--from',dest='previous',type=Path,required=True)
        cmd.add_argument('--check' if action=='verify' else '--out',type=Path,required=True)
        cmd.add_argument('--gmx')
        for k in ('analysis','charged','amber-home','gmxlib'):
            cmd.add_argument('--'+k,type=Path,required=formal and k=='analysis')
        if action in ('preview','prepare'):
            for k in ('seed','ld-seed'):
                cmd.add_argument('--'+k,action='append',default=[],metavar='MEMBER=INTEGER')
        if not formal:
            cmd.add_argument('--templates',type=Path,required=True)
            cmd.add_argument('--em-preview',type=Path)
        else:
            for k in ('em','review'):
                cmd.add_argument('--'+k,type=Path,required=True)
            cmd.add_argument('--member',choices=hand.NAMES,required=True)
            if action=='prepare':
                cmd.add_argument('--config',type=Path)
                cmd.add_argument('--set',dest='overrides',action='append',default=[])
                cmd.add_argument('--mdp',action='append',default=[])
            else:
                cmd.add_argument('--from-state',type=Path,required=True)
                cmd.add_argument('--run-dir',type=Path,required=True)
                if action=='recover':
                    cmd.add_argument('--previous-cpt',action='store_true')
    return cli


if __name__=='__main__':
    try:
        run(parser().parse_args())
    except Exception as exc:
        sys.exit('P2.6.2 REVIEW: '+str(exc))

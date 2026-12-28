"""P2.5.2. Preview, rebuild with genuine dual-phase results, or prepare reviewed EM1. No mdrun."""
from pathlib import Path
import argparse,sys,tempfile,time
import em,review252 as rv,export252 as xp,benchmark252,resp_source,receptor24 as rec
from mw import require,sha,read,save
from poses import load_poses,preflight
from gaussian_io import binary

SCHEMA='agro-3abv-preparation-1'
FLAGS=dict(mdrun=False,queued=False,gaussian=False,steps_executed=0,energy_evaluated=False,
           minimized=False,md_ready=False,convergence='NOT_EVALUATED')


def tools(a):
    gmx=binary(a.gmx,['gmx','gmx_mpi'])
    return gmx,rec.library(gmx,a.gmxlib)


def source_check(a,formal):
    require(not a.charged or a.analysis,'A P2.3 charge archive needs the P1.5.2 delivery')
    if a.analysis or formal:
        job,_,_,report=preflight(a.job)
        resp_source.precheck(a.analysis,job,report)
        if a.charged:
            require(read(a.charged/'manifest.json')['mode']=='apply','Expected same-task P2.3 apply')
    if formal:
        require(a.review and a.review.is_file(),'Provide the completed review file for this charge version')
        require(read(a.stages/'manifest.json')['with_resp2'] is True,
                'Rebuild P2.4.4 through P2.5.1 with RESP2 before requesting formal export')


def complex_system(a,mode,root,verify):
    formal=mode=='prepare'
    source_check(a,formal)
    doc=em.run(argparse.Namespace(**dict(vars(a),action='verify',check=a.stages)))
    poses,_=load_poses(a.job)
    records=rv.ledger(a,doc,poses)
    evidence=rv.evidence(a,doc)
    request=rv.request(evidence)
    if formal:
        review=rv.strict_json(a.review)
        rv.authorize(review,request)
        require(doc['with_resp2'] and all(v[1] is not None for v in records.values()),
                'No formal topology without verified charges for every member')
    else:
        require(not a.review,'Reviews can only accompany a formal request')
        review=request
    em.preview.emit(root,'evidence.json',evidence,verify)
    em.preview.emit(root,'review.json',review,verify)
    external=None
    if not verify or formal:
        external=tools(a)
        cfg=doc['config']
        require(rec.selected_ff(external[1],cfg['ff'],cfg['water'])[1]==read(a.repaired/'receptor/forcefield.json'),
                'Different force-field files')
    receptor=root/'receptor'
    if not verify:
        receptor.mkdir()
    for f,data in xp.receptor(a.repaired/'receptor',mode).items():
        em.preview.emit(receptor,f,data,verify)
    result=dict(stages_sha256=evidence['stages_sha256'],evidence_sha256=request['evidence_sha256'],
                review_sha256=sha(root/'review.json'),charge_status=doc['charge_status'],
                charge_proof=doc['charge_proof'],config=doc['config'],source_blockers=doc['blockers'],
                blockers=[] if formal else doc['blockers'],members={})
    mapping=[]
    for name,p in poses.items():
        status,table=xp.member(a,doc,root,p,*records[name],mode,external,verify)
        result['members'][name]=status
        mapping+=table
        print(mode,name,status['cip'],len(table),'rows',status['charge_status'],'EM1 compiled',
              status['compiled_steps'],'steps executed 0',flush=True)
    for src in (a.repaired,a.stages,a.audit,a.draft):
        require(read(src/'manifest.json')['files']==em.ligands.hashes(src),'Source changed during export')
    return result,mapping


def archive(a,out,mode,verify):
    if verify:
        prior=read(out/'manifest.json')
        require(sha(out/'manifest.json')==(out/'manifest.sha256').read_text().strip() and
            prior['schema']==SCHEMA and prior['mode']==mode and prior['files']==em.ligands.hashes(out),
            'Invalid mode, incomplete archive or content changed')
    if mode=='benchmark':
        result,rows=benchmark252.run(a,out,None if verify else tools(a),verify)
    else:
        result,rows=complex_system(a,mode,out,verify)
    formal=mode=='prepare'
    summary=list(result['members'].values())
    for name,table in [('summary',summary),('charge-map',rows),
                       ('hydrogens',[r for r in rows if r['element']=='H'])]:
        em.preview.emit(out,name+'.csv',table,verify)
    status=dict(mode=mode,charge_status=result['charge_status'],blockers=result['blockers'],
         formal_topology=formal,em1_prepared=formal,simulation_ready=False,**FLAGS)
    em.preview.emit(out,'readiness.json',status,verify)
    files=em.ligands.hashes(out)
    forbidden={'.tpr','.trr','.xtc','.edr','.cpt','.chk'}
    artifacts={f for f in files if Path(f).suffix.lower() in forbidden}
    require(artifacts==({n+'/em1.tpr' for n in result['members']} if formal else set()),
            'Wrong EM1 artifact inventory')
    record=dict(schema=SCHEMA,files=files,**result)
    record.update(status)
    if verify:
        require(record==prior,'Replayed evidence differs from export')
    else:
        save(out/'manifest.json',record)
        save(out/'manifest.sha256',sha(out/'manifest.json')+'\n')
    print('P2.5.2',a.action,mode,'PASS',result['charge_status'],result['blockers'],'NO EXECUTION',flush=True)
    return record


def rebuild(a,root):
    # The full rebuild is explicit and charge validation precedes preprocessing.
    source_check(a,False)
    job,mols,rows,report=preflight(a.job)
    resp_source.delivery(a.analysis,job,mols,rows,report)
    args=argparse.Namespace(**dict(vars(a),action='preview',audit=root/'audit',repaired=root/'repaired',
           stages=root/'stages',mdp=[],overrides=[],review=None))
    for module,target in ((em.accept,args.audit),(em.repair,args.repaired),(em,args.stages)):
        args.out=target
        module.run(args)
    args.out=root/'review'
    args.out.mkdir()
    archive(args,args.out,'preview',False)


def run(a):
    if a.action in ('verify','verify-benchmark'):
        mode='benchmark' if a.action=='verify-benchmark' else ('prepare' if a.review else 'preview')
        return archive(a,a.check,mode,True)
    target=a.out.resolve()
    require(not target.exists() and not a.out.is_symlink(),'Use a new output directory')
    for k,src in vars(a).items():
        if k!='out' and isinstance(src,Path):
            if k=='job' and a.action!='benchmark':
                src=src.parent
            require(src.resolve() not in target.parents and target!=src.resolve(),
                    'Output must be separate from inputs')
    if a.action=='prepare':
        source_check(a,True)
    elif a.action=='rebuild':
        source_check(a,False)
    target.parent.mkdir(parents=True,exist_ok=True)
    # Publish only a complete verified generation, never partial EM1 files.
    with tempfile.TemporaryDirectory(prefix='em252_',dir=str(target.parent)) as wd:
        candidate=Path(wd)/'new'
        candidate.mkdir()
        if a.action=='rebuild':
            rebuild(a,candidate)
        else:
            archive(a,candidate,a.action,False)
        require(not target.exists(),'Output appeared while preparing')
        for attempt in range(9):
            try:
                candidate.rename(target)
                break
            except OSError as exc:
                if getattr(exc,'winerror',None) not in (5,32) or attempt==8 or target.exists():
                    raise
                time.sleep(.05*2**attempt)


def parser():
    cli=argparse.ArgumentParser(description=__doc__)
    subs=cli.add_subparsers(dest='action',required=True)
    for action in ('preview','rebuild','prepare','verify','benchmark','verify-benchmark'):
        p=subs.add_parser(action)
        bench=action.endswith('benchmark')
        verify=action.startswith('verify')
        p.add_argument('--job',type=Path,required=True)
        p.add_argument('--analysis',type=Path,required=bench or action=='rebuild')
        p.add_argument('--amber-home',type=Path)
        p.add_argument('--check' if verify else '--out',type=Path,required=True)
        p.add_argument('--gmx')
        p.add_argument('--gmxlib',type=Path)
        if bench:
            p.add_argument('--benchmark',type=Path,required=True,help='P2.3 small benchmark only')
        else:
            p.add_argument('--from',dest='previous',type=Path,required=True)
            p.add_argument('--charged',type=Path)
            p.set_defaults(review=None)
            for k in ('pdb','draft','probe','dry','wet'):
                p.add_argument('--'+k,type=Path,required=True)
            if action=='rebuild':
                p.add_argument('--config',type=Path,help='Optional P2.5.1 protocol YAML or JSON')
            else:
                for k in ('audit','repaired','stages'):
                    p.add_argument('--'+k,type=Path,required=True)
                if action in ('prepare','verify'):
                    p.add_argument('--review',type=Path,help='Completed P2.5.2 decisions on matching verified inputs')
    return cli


if __name__=='__main__':
    try:
        run(parser().parse_args())
    except Exception as exc:
        sys.exit('P2.5.2 REVIEW: '+str(exc))

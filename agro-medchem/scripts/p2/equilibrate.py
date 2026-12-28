"""P2.6.1 protected NVT/NPT generator and static verifier. No production or simulation action."""
import argparse,sys,tempfile,time
from decimal import Decimal as D
from pathlib import Path
import prepare,em,protocol261 as pt,static261 as check,protocol251,receptor24 as rec
from poses import load_poses
from mw import require,read,save,sha

SCHEMA='agro-3abv-eq-static-1'
FLAGS=dict(static_only=True,mdrun=False,steps_executed=0,compiled_steps=0,gaussian=False,
    velocities_generated=False,energy_evaluated=False,queued=False,physical_em3=False,
    checkpoint_used=False,state_transfer_verified=False,simulation_ready=False,equilibrated=False)
emit=em.preview.emit
copy=em.repair.copy_checked


def upstream(a):
    if a.em_preview:
        import minimize
        opts={k:v for k,v in vars(a).items() if k!='em_preview'}
        batch=read(a.em_preview/'queue.json')
        require(batch['mode']=='SYNTHETIC','Expected only an optional synthetic EM audit')
        opts.update(action='verify',out=a.em_preview,retry=False,resume=False,stop_after=0,threads=1,
                    warn=batch['warn_A'],pause=batch['pause_A'],case=None)
        record=minimize.run(argparse.Namespace(**opts))
        require(record['status']=='SYNTHETIC_PASS' and not record['mdrun'] and not record['steps_executed']
                and all(not x['accepted_endpoint'] for x in record['members'].values()),
                'Unexpected synthetic predecessor')
    else:
        prepare.archive(a,a.prepared,'preview',True)
    meta=read(a.prepared/'manifest.json')
    require(meta['mode']=='preview' and not meta['formal_topology'] and not meta['em1_prepared'] and
            meta['stages_sha256']==sha(a.stages/'manifest.json'),'Invalid protected preparation')
    return meta


def phase(a,target,inputs,cfg,nonbonded,p,name,doc,baselines,probe,groups,tools,verify):
    sol,rows,x=inputs
    member=p['molecule']
    stage=target/name
    if not verify:
        stage.mkdir()
    selected=protocol251.selections(sol,cfg[name])
    mapping=em.stage_map(sol,selected,x)
    files,params,n=pt.files(a.repaired/member,cfg,name,nonbonded,selected)
    for f,v in files.items():
        emit(stage,f,v,verify)
    emit(stage,'restraint-map.csv',mapping,verify)
    previous={'NVT':'EM3','NPT1':'NVT','NPT2':'NPT1','NPT3':'NPT2'}[name]
    emit(stage,'commands.json',dict(argv=check.commands(bool(mapping)),temporary_tpr=True,
        marker_run_nonphysical=True,planned_predecessor=previous,planned_steps=n,
        compiled_input='../ionized.gro',reference='../ionized.gro' if mapping else None,
        planned_reference='accepted EM3' if mapping else None,**FLAGS),verify)
    q=[D(r['resp2_e']) for r in rows] if doc['with_resp2'] else None
    results={}
    for tag in ('static','markers'):
        marker=tag=='markers'
        if not verify:
            check.compile_only(tools,stage,files,probe if marker else None)
        out=stage/'markers' if marker else stage
        results[tag],pairs=check.audit(out,baselines[tag],params,selected,sol,x,doc['box']['cell_nm'],
            p,rows,q,marker,groups)
        if marker:
            require(pairs==main_pairs,'Marker constrained pairs differ from primary')
        else:
            main_pairs=pairs
    main,test=results.values()
    require(all(main[k]==test[k] for k in ('counts','atoms','cip','coordinates_sha256','ligand_AB_rows',
            'thermostat','dof','reference_frame')) and
            test['decoded_reference_rows']==doc['members'][member]['compiled']['markers']['decoded_reference_rows'],
            'Incorrect marker recovery')
    expected=read(a.stages/'manifest.json')['members'][member]['stages']['EM1']['static']
    require(main['coordinates_sha256']==expected['coordinates_sha256'],'Coordinate rows differ from P2.5.1')
    counts=main['counts']
    require(sum(counts.values())==len(mapping) and main['waters_settle']==doc['members'][member]['summary']['waters'],
            'Restraint or water count changed')
    s=cfg[name]
    info=dict(molecule=member,stage=name,pose_id=p['pose_id'],cip=str(main['cip']),atoms=main['atoms'],
        duration_ps=s['duration_ps'],dt_ps=params['dt'],planned_steps=n,compiled_steps=0,steps_executed=0,
        protein=s['protein'],protein_k=s['protein_k'],B=counts['B'],C=counts['C'],D=counts['D'],
        ligand=s['ligand'],ligand_k=s['ligand_k'],LIG=counts['L'],restrained=len(mapping),
        restrained_H=0,restrained_water_ions=0,reference_frame=main['reference_frame'],
        tcoupl=params['tcoupl'],temperature_K=cfg['common']['temperature_K'],tau_t_ps=cfg['common']['tau_t_ps'],
        **main['thermostat'],pcoupl=s['pcoupl'],pressure_bar=params.get('ref-p',''),tau_p_ps=params.get('tau-p',''),
        scaling=params.get('refcoord-scaling','no'),h_constraints=len(main_pairs),waters=main['waters_settle'],
        ligand_mapped=len(rows),mapped_H=sum(r['element']=='H' for r in rows),charge_status=doc['charge_status'],
        notes=len(main['notes']),status='STATIC_PASS',equilibrium='NOT_EVALUATED')
    record=dict(summary=info,**results,**FLAGS)
    emit(stage,'checks.json',record,verify)
    if mapping and s['pcoupl']=='Parrinello-Rahman':
        print('REVIEW BEFORE DYNAMICS:',member,name,'uses position restraints with Parrinello-Rahman.'
              ' Check stability and grompp notes.',flush=True)
    print(member,name,'STATIC_PASS',len(mapping),'posres',len(main_pairs),'H constraints',
          main['reference_frame'],'zero steps',flush=True)
    return record,main_pairs


def outputs(a,root,meta,cfg,tools,verify):
    doc=read(a.repaired/'manifest.json')
    poses,_=load_poses(a.job)
    require(list(poses)==list(meta['members'])==['R-Pyd','S-Pyd'],'Expected paired 3ABV Pyd inputs')
    saved=read(a.stages/'protocol.json')['common']
    nonbonded={k:saved[k] for k in ('rcoulomb','rvdw','fourierspacing','pme-order')}
    emit(root,'protocol.json',cfg,verify)
    if not verify:
        (root/'receptor').mkdir()
    for k in check.RECEPTOR:
        copy(a.repaired/'receptor'/k,root/'receptor'/k,verify)
    copy(a.stages/'alignment.ndx',root/'alignment.ndx',verify)
    copy(a.stages/'pocket.csv',root/'pocket.csv',verify)
    state=dict(schema=SCHEMA,mode='3ABV B/C/D PROTECTED PREVIEW',static='PASS',
        charge_status=meta['charge_status'],blockers=meta['blockers']+['REAL_UNRESTRAINED_EM3_REQUIRED'],
        starting_coordinates='P2.4.5 repaired, no EM or equilibration endpoint',**FLAGS)
    record=dict(**state,prepared_sha256=sha(a.prepared/'manifest.json'),stages_sha256=meta['stages_sha256'],
        synthetic_audit_sha256=sha(a.em_preview/'manifest.json') if a.em_preview else None,
        repaired_sha256=sha(a.repaired/'manifest.json'),protocol=cfg,nonbonded=nonbonded,
        config=doc['config'],members={})
    summary=[]
    mappings=[]
    coupling=[]
    for name,p in poses.items():
        source=a.repaired/name
        dst=root/name
        if not verify:
            dst.mkdir()
        for k in check.MEMBER+['original-pose.sdf','original-atoms.csv']:
            copy(source/k,dst/k,verify)
        inputs=em.read_member(a,p,doc)
        sol,rows,x=inputs
        require((a.prepared/name/'system.gro').read_bytes().split(b'\n',1)[1]==
            (dst/'ionized.gro').read_bytes().split(b'\n',1)[1] and
            sha(dst/'index.ndx')==sha(a.prepared/name/'index.ndx'),'Unexpected P2.5.2 coordinates or index')
        groups=check.index_groups(dst/'index.ndx',sol,len(x))
        emit(dst,'orientations.csv',em.local_sites(poses[doc['inputs']['reference']],p),verify)
        baselines={tag:check.baseline(source/tag) for tag in ('static','markers')}
        probe=em.asm.topology_texts(doc['config'],p,a.draft/name,rows,True)[0]['ligand.itp']
        info=dict(source_gro_sha256=sha(dst/'ionized.gro'),index_sha256=sha(dst/'index.ndx'),stages={})
        mapped=[{k:r[k] for k in ('molecule','pose_id','member_row','atom','element','source_row',
                  'itp_row','system_row','dump_index','parent_row','parent_system','reference_row',
                  'reference_parent','gas_file_row','water_file_row','resp2_e','charge_status')} for r in rows]
        for stage in pt.PHASES:
            result,table=phase(a,dst,inputs,cfg,nonbonded,p,stage,doc,baselines,probe,groups,tools,verify)
            if stage=='NVT':
                constraints=table
            else:
                require(table==constraints,'Hydrogen constraints changed across stages')
            for r,j in zip(mapped,result['markers']['decoded_reference_rows']):
                r[stage+'_reference_row']=j
            info['stages'][stage]=result
            summary.append(result['summary'])
            for k,v in groups.items():
                coupling.append(dict(molecule=name,stage=stage,group=k,count=len(v),first=v[0],last=v[-1],
                    dof=result['static']['dof'][k],temperature_K=cfg['common']['temperature_K'],
                    tau_t_ps=cfg['common']['tau_t_ps'],all_indices_verified=True))
        for key in ('static','markers'):
            for tag in ('coordinates_sha256','nonrestraint_sha256'):
                require(len({v[key][tag] for v in info['stages'].values()})==1,'Different '+tag+' between phases')
        emit(dst,'h-constraints.csv',constraints,verify)
        record['members'][name]=info
        mappings+=mapped
    for k,v in [('summary.csv',summary),('coupling.csv',coupling),('ligand-map.csv',mappings),
                ('hydrogens.csv',[r for r in mappings if r['element']=='H']),('readiness.json',state)]:
        emit(root,k,v,verify)
    for src in (a.repaired,a.stages,a.prepared,a.draft):
        require(read(src/'manifest.json')['files']==em.ligands.hashes(src),'Changed input archive')
    record['files']=em.ligands.hashes(root)
    require(not any(Path(k).suffix.lower() in ('.tpr','.cpt','.edr','.trr','.xtc','.chk','.g96')
                    for k in record['files']),'Unexpected simulation artifact')
    return record


def run(a):
    if a.action=='plan':
        import json
        cfg=pt.resolve(a)
        print(json.dumps(dict(protocol=cfg,planned_steps={k:pt.steps(cfg[k]['duration_ps'],cfg['common']['dt_ps'])
            for k in pt.PHASES},**FLAGS),indent=2))
        return
    verify=a.action=='verify'
    out=a.check if verify else a.out
    target=out.resolve()
    require(not out.is_symlink(),'Use a separate output tree')
    for k,path in vars(a).items():
        if isinstance(path,Path) and k not in ('out','check'):
            src=(path.parent if k=='job' else path).resolve()
            require(target!=src and src not in target.parents and target not in src.parents,'Input/output overlap')
    if verify:
        saved=read(target/'manifest.json')
        require(saved['schema']==SCHEMA and (target/'manifest.sha256').read_text().strip()==sha(target/'manifest.json')
                and saved['files']==em.ligands.hashes(target),'Changed or incomplete static archive')
        cfg=pt.validate(read(target/'protocol.json'))
        require((saved['synthetic_audit_sha256'] is not None)==bool(a.em_preview),'Match --em-preview to archive')
    else:
        require(not target.exists(),'Use a new preview directory')
        cfg=pt.resolve(a)
    meta=upstream(a)
    if verify:
        require(saved==outputs(a,target,meta,cfg,None,True),'Replayed static evidence differs')
    else:
        tools=prepare.tools(a)
        require(rec.selected_ff(tools[1],meta['config']['ff'],meta['config']['water'])[1]==
                read(a.repaired/'receptor/forcefield.json'),'GROMACS parameter library changed')
        target.parent.mkdir(parents=True,exist_ok=True)
        with tempfile.TemporaryDirectory(prefix='stage261_',dir=str(target.parent)) as temp:
            folder=Path(temp)/'new'
            folder.mkdir()
            record=outputs(a,folder,meta,cfg,tools,False)
            save(folder/'manifest.json',record)
            save(folder/'manifest.sha256',sha(folder/'manifest.json')+'\n')
            for i in range(9):
                try:
                    require(not target.exists(),'Output appeared during preparation')
                    folder.rename(target)
                    break
                except OSError as exc:
                    if getattr(exc,'winerror',None) not in (5,32) or i==8:
                        raise
                    time.sleep(.05*2**i)
    print('P2.6.1',a.action,'STATIC_PASS | 8 primary + 8 marker checks | no velocities, EM, MD or queue',flush=True)


def parser():
    cli=argparse.ArgumentParser(description=__doc__,allow_abbrev=False)
    sub=cli.add_subparsers(dest='action',required=True)
    for action in ('plan','preview','verify'):
        p=sub.add_parser(action,allow_abbrev=False)
        p.set_defaults(review=None)
        if action!='verify':
            p.add_argument('--config',type=Path)
            p.add_argument('--mdp',action='append',default=[],metavar='NVT=excerpt.mdp')
            p.add_argument('--set',dest='overrides',action='append',default=[],metavar='SECTION.key=value')
        if action=='plan':
            continue
        for k in ('job','pdb','draft','probe','dry','wet','audit','repaired','stages','prepared'):
            p.add_argument('--'+k,type=Path,required=True)
        p.add_argument('--from',dest='previous',type=Path,required=True)
        p.add_argument('--out' if action=='preview' else '--check',type=Path,required=True)
        p.add_argument('--gmx')
        for k in ('gmxlib','analysis','charged','amber-home','em-preview'):
            p.add_argument('--'+k,type=Path)
    return cli


if __name__=='__main__':
    try:
        run(parser().parse_args())
    except Exception as exc:
        sys.exit('P2.6.1 REVIEW: '+str(exc))

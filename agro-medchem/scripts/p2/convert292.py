"""P2.9.2 static Amber topology preview. No energy engine or simulation entry point."""
import argparse
import gc
import sys
import tempfile
from pathlib import Path
import handoff291 as h
import gmx292 as g
import amber292 as am
import records292 as rec
from mw import save, require, table, sha

SCHEMA='agro-292-static-amber-1'
SOURCES=('handoff','production','dry','draft','small','charges')


def paths(a):
    return {k:getattr(a,k) for k in SOURCES if getattr(a,k) is not None}


def inputs(a):
    require(bool(a.charges)==bool(a.small), 'Use --charges and --small together')
    hashes={k:sha(d/'manifest.json') for k,d in paths(a).items()}
    meta, doc, contexts = h.open_package(a.handoff)
    prod, dry, draft = [g.m.p.seal(d) for d in (a.production,a.dry,a.draft)]
    require(doc['checked']==hashes['production'] and prod['schema']=='agro-3abv-production-static-271-1'
            and doc['clock']==prod['plan']['schedule'] and prod['mode']=='SYNTHETIC'
            and prod['status']=='TEST_PASS' and all(prod['members'][n]=='TEST_PASS' for n in g.NAMES)
            and not any(prod[k] for k in ('compiled_steps','formal_tpr','steps_executed','mdrun','permit_execution'))
            and doc['dry']==hashes['dry']==prod['plan']['inputs']['dry'], 'Unmatched P2.7.1 static production evidence')
    require(dry['schema']=='agro-dry-preview-1' and dry['mode']=='3ABV BCD dry preview'
            and dry['inputs']['draft_sha256']==hashes['draft'] and dry['config']['ff']=='amber99sb-ildn'
            and draft['schema']=='agro-p222-1' and draft['profile']=='GAFF 2.2.30'
            and draft['charges']=='WAITING_RESP2' and draft['status']=='REVIEW_PARAMETERS'
            and draft['policy']==dry['inputs']['nitrogen']=='aromatic'
            and dry['inputs']['job_sha256']==prod['plan']['inputs']['job']==draft['job_sha256']
            and not draft['simulation_ready'],'Unmatched GAFF 2.2.30 aromatic draft or receptor')
    for n in g.NAMES:
        require(draft['members'][n]['pose_id']==contexts[n].status['pose_id'] and
                sha(a.production/n/'system-map.csv.gz')==sha(a.handoff/'source'/n/'system-map.csv.gz'),
                'Pose or production atom provenance differs')
    if a.small:
        sm, charge = g.m.p.seal(a.small),g.m.p.seal(a.charges)
        require(sm['schema']=='agro-3abv-preparation-1' and sm['test_only'] and not sm['formal_topology']
                and sm['charge_status']=='TEMPLATE_ONLY' and sm['source_sha256']==hashes['charges']
                and sm['source']==charge['source'] and charge['schema']=='agro-p23-1' and charge['real_charges']
                and charge['parameters']['profile']=='GAFF 2.2.30' and charge['reference']=='sample-02'
                and sm['mode']==charge['mode']=='benchmark' and not charge['simulation_ready']
                and all(sm['members'][n]['cip']==charge['members'][n]['cip']=={'2':side}
                        for n,side in zip(g.SMALL,'RS')), 'Unmatched real-charge benchmark')
    return hashes, contexts


def emit(path, rows, writing):
    if writing:
        table(path,rows)
    else:
        h.check_table(path,rows)


def audit_member(a, pm, root, n, ctx, writing):
    small = n in g.SMALL
    d = root/('templates' if small else 'complexes')/n
    if writing:
        d.mkdir(parents=True)
    ref = g.reference(a.small/n) if small else g.reference(a.production/n,a.draft/n)
    rows = rec.template(a,n,ref) if small else rec.pyd(a,n,ref,ctx)
    if not small:
        emit(d/'type-alias.csv',[dict(gaff_type=k[4:],gromacs_type=k,amber_type=v)
                                 for k,v in ref.aliases.items()],writing)
        leap = rec.impropers(pm.amber.AmberParm(str(a.draft/n/'leap/aromatic/ligand.prmtop')),0)
    amber=am.prepare(pm,ref)
    records, data, pairsets, imp = [], {}, {}, {}
    for model in am.MODELS:
        if writing:
            am.write(amber,ref,d/model,model)
        for label,(lo,hi) in am.bounds(ref).items():
            path=d/model/(label+'.prmtop')
            q=pm.amber.AmberParm(str(path))
            title=''.join(q.parm_data['TITLE']).replace(' ','')
            require(title=='P292PREVIEWONLYNOSOLVER' and am.MODELS[model] in q.parm_data['RADIUS_SET'][0],
                    'Unexpected Amber title or continuum radii set')
            summary, values, pairs, _ = am.audit(q,ref,label,model)
            data[model,label]=values
            pairsets[model,label]=pairs
            records.append(dict(member=n,scope='TEMPLATE_ONLY' if small else 'SYNTHETIC_ONLY',**summary))
            if not small and label!='REC':
                imp[model,label]=rec.impropers(q,g.P if label=='COM' else 0)
            del q
            gc.collect()
        if not small:
            require(pairsets[model,'COM']=={**pairsets[model,'REC'],**pairsets[model,'LIG']},
                    'COM 1-4 terms do not partition into REC and LIG')
        print(n,model,'PRMTOP readback passed',flush=True)
    require(all(pairsets['PB',k]==pairsets['GB',k] for k in am.bounds(ref)), 'Model-dependent MM pairs')
    cross=rec.crosswalk(n,ref,rows,data)
    emit(d/'atoms.csv',cross,writing)
    emit(d/'hydrogens.csv',[v for v in cross if v['element']=='H'],writing)
    emit(d/'ligand.csv',cross if small else cross[g.P:],writing)
    emit(d/'pairs14.csv',[dict(first=i+1,second=j+1,first_atom=ref.atoms[i]['name'],second_atom=ref.atoms[j]['name'],
         component='LIG' if small or i>=g.P else 'REC',scee=s,scnb=l,zero_lj=z,zero_barrier_carrier=carrier,
         c6_14=ref.pairs[i,j][0],c12_14=ref.pairs[i,j][1])
         for (i,j),(s,l,z,carrier) in sorted(pairsets['PB','LIG' if small else 'COM'].items())],writing)
    if not small:
        require(imp['PB','COM']==imp['GB','COM'] and imp['PB','LIG']==imp['GB','LIG'], 'Model-dependent improper')
        centers=rec.centers(a,n,imp['PB','COM'],imp['PB','LIG'],leap)
        emit(d/'impropers.csv',centers,writing)
        site_rows={}
        for v in cross:
            site_rows.setdefault(v['site'],{k:v[k] for k in ('site','residue','component','com_res','component_res')})
        emit(d/'residues.csv',list(site_rows.values()),writing)
        require(len(site_rows)==480 and len(centers)==12, 'Incomplete residue or improper index')
    else:
        centers=[]
    return records,centers,cross if small else cross[g.P:]


def process(a, root, pm, writing):
    hashes, contexts=inputs(a)
    existing=None if writing else g.m.p.seal(root)
    if existing is not None:
        require(existing['schema']==SCHEMA and existing['inputs']==hashes and
                existing['parmed']==am.identity(pm),'Changed upstream evidence or conversion library')
    reports,sites,ligands=[],[],[]
    for n in g.NAMES+(g.SMALL if a.small else ()):
        stats,rows,lig=audit_member(a,pm,root,n,contexts.get(n),writing)
        reports.extend(stats)
        sites.extend(v for v in rows if v['center'] in g.CENTERS)
        ligands.extend(lig)
        gc.collect()
    emit(root/'summary.csv',reports,writing)
    emit(root/'five-centers.csv',sites,writing)
    emit(root/'ligands.csv',ligands,writing)
    if a.small:
        emit(root/'template-charges.csv',[v for v in ligands if v['member'] in g.SMALL],writing)
    # Replay the sealed P2.9.1 stream separately. No frame is handed to an energy engine.
    h.verify(a.handoff,hashes['handoff'])
    for k,folder in paths(a).items():
        require(g.m.p.seal(folder) and sha(folder/'manifest.json')==hashes[k],'Input changed during conversion')
    meta=dict(schema=SCHEMA,**g.m.p.FLAGS,inputs=hashes,parmed=am.identity(pm),models=am.MODELS,
              receptor='3ABV',model='B',ff='amber99sb-ildn',ligand_ff='GAFF 2.2.30',
              protocol='aromatic',topology_converted=True,physical_amber_ready=False,
              pyd_charge_source='ZERO_PLACEHOLDER',templates_verified=bool(a.small),
              mmpbsa_executed=False,calculation_ready=False,
              blockers=[b for b in h.BLOCKERS if b!='AMBER_TOPOLOGY_NOT_GENERATED'],results=reports)
    if writing:
        return g.m.p.w.r.minimize.publish(root,meta)
    require(existing==dict(meta,files=existing['files']) and g.m.p.seal(root)==existing,'Invalid preview result')
    return existing


def run(a):
    pm=am.dependency(a.parmed_dir)
    if a.cmd=='verify':
        return process(a,a.check,pm,False)
    g.m.p.fresh(a.out,*paths(a).values())
    with tempfile.TemporaryDirectory(dir=str(a.out.parent),prefix='preview292_') as tmp:
        root=Path(tmp)/'result'
        meta=process(a,root,pm,True)
        require(g.m.p.seal(root)==meta, 'Invalid output archive')
        g.m.p.commit(root,a.out)
        return meta


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__,allow_abbrev=False)
    sub=cli.add_subparsers(dest='cmd',required=True)
    for cmd in ('preview','verify'):
        arg=sub.add_parser(cmd,allow_abbrev=False)
        for flag in SOURCES:
            arg.add_argument('--'+flag,type=Path,required=flag not in ('small','charges'))
        arg.add_argument('--parmed-dir',type=Path,help='Parent of an isolated parmed package')
        arg.add_argument('--out' if cmd=='preview' else '--check',type=Path,required=True)
    try:
        result=run(cli.parse_args())
        print('P2.9.2 STATIC PREVIEW ONLY',len(result['results']),'topologies. No energy calls.')
    except Exception as e:
        sys.exit('P2.9.2 REVIEW: '+str(e))

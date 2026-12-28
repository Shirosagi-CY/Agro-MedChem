"""P2.4.4 preview acceptance and protected reconstruction. No MD, no Gaussian."""
from pathlib import Path
from decimal import Decimal as D
import argparse,sys,shutil,re
import numpy as np
import wet,ligands,quality244 as qc,rebuild244 as rebuild
import preview as drycli,static243 as ev,static24 as st,receptor24 as rec,geometry243 as geo
from mw import require,save,read,sha,scratch
from poses import load_poses,csvrows,preflight
from gaussian_io import binary
from resp_source import precheck

SCHEMA='agro-3abv-acceptance-1'
MDP=st.MDP+' -DPOSRES -DPOSRES_LIG\nld-seed = 244\ncoulombtype = PME\n'
COMMANDS=[['grompp','-f','audit.mdp','-c','ionized.gro','-r','ionized.gro','-n','index.ndx',
           '-p','topol.top','-pp','audit.pp.top','-o','audit.tpr'],['dump','-s','audit.tpr']]


def check_method(dump):
    require(re.findall(r'(?m)^\s*coulombtype\s*=\s*(\S+)',dump)==['PME']
            and re.findall(r'(?m)^\s*nsteps\s*=\s*(\S+)',dump)==['0'],
            'Final acceptance requires a zero-step PME compilation')


def static(source,out,tools,verify):
    target=out/'static'
    if not verify:
        target.mkdir()
    drycli.emit(target,'audit.mdp',MDP,verify)
    drycli.emit(target,'commands.json',dict(argv=COMMANDS,nsteps=0,mdrun=False),verify)
    dumped=target/'dump.txt.gz'
    expanded=target/'expanded.txt.gz'
    if not verify:
        gmx,lib=tools
        with scratch('final244_') as temp:
            wd=temp/'member'
            wd.mkdir()
            (temp/'receptor').mkdir()
            for path in (source.parent/'receptor').glob('*.itp'):
                shutil.copyfile(path,temp/'receptor'/path.name)
            for path in list(source.glob('*.itp'))+[source/k for k in ('ionized.gro','topol.top','index.ndx')]:
                shutil.copyfile(path,wd/path.name)
            save(wd/'audit.mdp',MDP)
            save(target/'grompp.log',rec.execute(gmx,lib,COMMANDS[0],wd))
            ev.archive(expanded,(wd/'audit.pp.top').read_text('utf8',errors='replace'))
            ev.archive(dumped,rec.execute(gmx,lib,COMMANDS[1],wd))
    ev.check_log((target/'grompp.log').read_text('utf8'),0)
    dump=ev.archive(dumped)
    check_method(dump)
    return dump,ev.archive(expanded)


def inventory(folder,doc,meta):
    cfg,plan=doc['config'],doc['salt']
    ms=meta['molecules']
    groups=wet.ndx(folder/'index.ndx')
    n=meta['summary']['dry_atoms']
    first=meta['summary']['first']
    last=meta['summary']['final_atoms']
    k=cfg['water_sites']
    require(ms==dict(Protein_chain_B=1,Protein_chain_C=1,Protein_chain_D=1,LIG=1,
        SOL=meta['summary']['water_after'],NA=plan['NA'],CL=plan['CL']),'Molecule block count mismatch')
    require(groups['System']==list(range(1,last+1)) and groups['Protein']==list(range(1,first))
        and groups['LIG']==list(range(first,n+1)) and groups['Protein_LIG']==list(range(1,n+1))
        and groups['SOL']+groups['NA']+groups['CL']==groups['Water_and_ions']==list(range(n+1,last+1))
        and groups['NA']+groups['CL']==groups['Ions'] and len(groups['SOL'])==ms['SOL']*k
        and len(groups['NA'])==ms['NA'] and len(groups['CL'])==ms['CL'],'Final index groups inconsistent')
    require(len(groups['LIG_Heavy'])==n-first+1-meta['summary']['ligand_H'] and
            groups['Chain_B']+groups['Chain_C']+groups['Chain_D']==groups['Protein'],
            'Protein chain or ligand heavy index mismatch')
    return ms


def check_member(a,src,out,doc,name,p,tools,verify,charged):
    folder=src/name
    dest=out/name
    if not verify:
        dest.mkdir()
    emit=lambda k,v:drycli.emit(dest,k,v,verify)
    meta=doc['members'][name]
    summary=meta['summary']
    ms=inventory(folder,doc,meta)
    k=doc['config']['water_sites']
    m=np.array(doc['box']['cell_nm'])
    shift=np.array(doc['box']['translation_nm'])
    actual='reconstructed' if charged else 'zero'
    rows=csvrows(folder/'ligand-map.csv')
    values=[D(r['resp2_e']) for r in rows] if charged else None
    require(all(r['charge_status']==doc['charge_status'] and bool(r['resp2_e'])==charged for r in rows),
            'Charge status mismatch')
    geo,issues,orient,contacts=qc.audit(folder,a.dry/name,m,shift,summary,k,p,actual)
    xyz=geo_coords(folder)
    dump,expanded=static(folder,dest,tools,verify)
    check=ev.inspect(dump,expanded,'zero',a.dry/name,p,rows,ms,xyz,m,0,values)
    require(check==meta[actual],'Independent PME compilation differs from accepted solvent data')
    require(check['formal_charge_e']==0 and abs(D(check['charge_e']))<=D('0.0001') and
            check['atoms']==summary['final_atoms'],'Unexpected full-system charge or atom count')
    emit('geometry-flags.csv',issues)
    emit('orientation.csv',orient)
    emit('short-contacts.csv',contacts)
    for i,r in enumerate(rows):
        ref=int(r['reference_row'])
        require(meta['markers']['decoded_reference_rows'][i]==ref and r['reference_row']==r['final_reference_row'],
                'Wrong mapping after rebuild')
        r.update(accepted_reference_row=ref,acceptance_status=doc['charge_status'])
        if charged:
            r.update({'audit_'+key:value for key,value in check['charge_readback'][i].items()})
    emit('ligand-map.csv',rows)
    inventory_rows=[]
    groups=wet.ndx(folder/'index.ndx')
    for group in ('Chain_B','Chain_C','Chain_D','LIG','SOL','NA','CL'):
        indices=groups[group]
        require(indices==list(range(indices[0],indices[-1]+1)),'Discontinuous molecule block')
        inventory_rows.append(dict(group=group,first=indices[0],last=indices[-1],atoms=len(indices),
            molecules=ms.get(group,1)))
    emit('inventory.csv',inventory_rows)
    status=dict(molecule=name,pose_id=summary['pose_id'],cip=str(geo['cip']),
        final_atoms=len(xyz),protein_atoms=summary['first']-1,ligand_atoms=len(rows),ligand_H=summary['ligand_H'],
        waters=ms['SOL'],NA=ms['NA'],CL=ms['CL'],formal_charge_e=check['formal_charge_e'],
        topology='PASS',mapping='PASS',charge_status=doc['charge_status'],orientation_count=geo['orientations'],
        bond_flags=geo['bond_flags'],angle_flags=geo['angle_flags'],close_pairs=geo['close_pairs'],
        water_flags=geo['flagged_waters'],structure='REVIEW',simulation_ready=False)
    result=dict(summary=status,geometry=geo,compiled=check,periodic=meta['geometry'],
        distances=meta['distances'],dry_contacts=meta['dry_short_contacts'],
        ligand_range=[summary['first'],summary['last']],solvate_warnings=meta['solvate_warnings'])
    emit('checks.json',result)
    print(name,'topology + map PASS, geometry REVIEW:',len(issues),'bonded flags,',len(contacts),'contacts',flush=True)
    return result,rows


def geo_coords(folder):
    return geo.coords((folder/'ionized.gro').read_text('ascii').splitlines()[2:-1],8)


def options(a):
    require(not a.charged or a.analysis,'--charged must be accompanied by its P1.5.2 --analysis')
    verify=a.action=='verify'
    root=a.check if verify else a.out
    if verify:
        saved=read(root/'manifest.json')
        require(saved['schema']==SCHEMA and sha(root/'manifest.json')==(root/'manifest.sha256').read_text().strip()
            and ligands.hashes(root)==saved['files'],'Acceptance directory incomplete or altered')
        require(saved['with_resp2']==bool(a.analysis) and saved['external_apply']==bool(a.charged),
                'Verification requires the same charge sources')
    else:
        excluded=[a.wet,a.dry,a.job.parent,a.previous,a.draft,a.probe,a.analysis,a.charged]
        require(not root.exists() and all(t is None or t.resolve() not in root.resolve().parents for t in excluded),
                'Use a fresh acceptance folder outside inputs')
        saved=None
    if a.analysis:
        job,_,_,report=preflight(a.job)
        precheck(a.analysis,job,report)
        if a.charged:
            require(read(a.charged/'manifest.json')['mode']=='apply','Only P2.3 apply may supply charges')
    return root,verify,saved


def run(a):
    root,verify,saved=options(a)
    baseline=wet.run(argparse.Namespace(**dict(vars(a),action='verify',check=a.wet)))
    require(baseline['schema']==wet.SCHEMA and baseline['charge_status']=='WAITING_RESP2'
            and not baseline['simulation_ready'],'Require the original P2.4.3 preview')
    tools=None
    if not verify:
        gmx=binary(a.gmx,['gmx','gmx_mpi'])
        lib=rec.library(gmx,a.gmxlib)
        cfg=baseline['config']
        _,ff=rec.selected_ff(lib,cfg['ff'],cfg['water'])
        require(ff==read(a.dry/'receptor/forcefield.json'),'Force field differs from input')
        tools=(gmx,lib)
        root.mkdir(parents=True)
    charged=bool(a.analysis)
    source=a.wet
    doc=baseline
    if charged:
        adapter=rebuild.Rebuild(a,root,baseline)
        doc=rebuild.reconstruct(a,root,baseline,adapter,verify)
        source=root/'rebuilt'
    poses,_=load_poses(a.job)
    blockers=['REVIEW_PARAMETERS','REVIEW_STRUCTURE']
    if not charged:
        blockers.insert(0,'WAITING_RESP2')
    record=dict(schema=SCHEMA,mode='3ABV B/C/D preview only',inputs=doc['inputs'],with_resp2=charged,
        external_apply=bool(a.charged),charge_proof=doc.get('charge_input'),charge_status=doc['charge_status'],
        baseline_sha256=sha(a.wet/'manifest.json'),source_sha256=sha(source/'manifest.json'),
        verification='PASS',structure='REVIEW',blockers=blockers,simulation_ready=False,steps_executed=0,
        gaussian=False,mdrun=False,box=doc['box'],config=doc['config'],salt=doc['salt'],thresholds=qc.LIMITS,members={})
    rows=[]
    for name,p in poses.items():
        item,mapped=check_member(a,source,root,doc,name,p,tools,verify,charged)
        record['members'][name]=item
        rows+=mapped
    for key,value in [('summary',[r['summary'] for r in record['members'].values()]),('ligand-map',rows),
                    ('hydrogens',[r for r in rows if r['element']=='H'])]:
        drycli.emit(root,key+'.csv',value,verify)
    drycli.emit(root,'readiness.json',{k:record[k] for k in ('charge_status','verification','structure','blockers',
                'simulation_ready','steps_executed','gaussian','mdrun')},verify)
    record['files']=ligands.hashes(root)
    require(not any(Path(f).suffix.lower() in ('.tpr','.trr','.xtc','.edr','.cpt') for f in record['files']),
            'Unexpected simulation input or output')
    if verify:
        require(record==saved,'Recomputed full-system evidence differs')
    else:
        save(root/'manifest.json',record)
        save(root/'manifest.sha256',sha(root/'manifest.json')+'\n')
    print('P2.4.4',a.action,'static PASS,',', '.join(blockers),'NO MD',flush=True)
    return record


def parser():
    cli=argparse.ArgumentParser(description=__doc__)
    sub=cli.add_subparsers(dest='action',required=True)
    for action in ('preview','verify'):
        p=sub.add_parser(action)
        for key in ('pdb','job','draft','probe','dry','wet','amber-home','analysis','charged'):
            p.add_argument('--'+key,type=Path,required=key not in ('amber-home','analysis','charged'))
        p.add_argument('--from',dest='previous',type=Path,required=True)
        if action=='preview':
            p.add_argument('--out',type=Path,required=True)
            p.add_argument('--gmx')
            p.add_argument('--gmxlib',type=Path)
        else:
            p.add_argument('--check',type=Path,required=True)
    return cli


if __name__=='__main__':
    try:
        run(parser().parse_args())
    except Exception as exc:
        sys.exit('P2.4.4 REVIEW: '+str(exc))

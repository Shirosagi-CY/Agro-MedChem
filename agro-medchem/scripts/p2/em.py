"""P2.5.1. Plan and verify 3ABV mode B static EM previews. No execution or queue."""
from pathlib import Path
from itertools import product
from decimal import Decimal as D
import sys,argparse,json
import numpy as np
from scipy.spatial.distance import cdist
import repair,preview,accept,ligands,protocol251 as pt,static251 as check
import receptor24 as rec,assembly24 as asm
from mw import require,save,sha,read
from poses import load_poses,local_sites,validate_xyz,csvrows
from gaussian_io import binary

SCHEMA='agro-3abv-em-static-1'
FLAGS=dict(simulation_ready=False,gaussian=False,mdrun=False,queued=False,steps_executed=0,
           energy_evaluated=False,energy_minimized=False,convergence='NOT_EVALUATED')


def pocket(inputs,m,cutoff):
    # Fixed union across members. Never use nearest-neighbour assignment for ligand IDs.
    result={}
    union=set()
    for name,(solute,rows,x) in inputs.items():
        pi=np.array([i for i,r in enumerate(solute) if r['element']!='H' and r['chain']!='L'])
        li=np.array([int(r['system_row'])-1 for r in rows if r['element']!='H'])
        dist=np.full((len(pi),len(li)),np.inf)
        for t in product((-1,0,1),repeat=3):
            np.minimum(dist,cdist(x[pi],x[li]+np.array(t)@m)*10,out=dist)
        near={}
        for i,j,d in zip(pi,li[dist.argmin(axis=1)],dist.min(axis=1)):
            r=solute[i]
            key=(r['chain'],int(r['resid']),r['residue'])
            if key not in near or d<near[key]['distance_A']:
                near[key]=dict(molecule=name,chain=key[0],resid=key[1],residue=key[2],
                    distance_A=float(d),inside=bool(d<=cutoff),protein_atom=r['atom'],protein_row=int(i)+1,
                    ligand_atom=solute[j]['atom'],ligand_row=int(j)+1)
            if d<=cutoff:
                union.add(key)
        result[name]=near
    require(union,'No pocket residues within selected radius')
    sites=[dict(result[n][k],distance_A=round(result[n][k]['distance_A'],6)) for n in inputs for k in sorted(union)]
    fit=[int(r['system_row']) for r in solute if r['atom'] in pt.BACKBONE and
         (r['chain'],int(r['resid']),r['residue']) in union]
    require(len(fit)==3*len(union),'Missing backbone atom in pocket')
    summary=dict(cutoff_A=cutoff,union=len(union),common=sum(all(item[k]['inside'] for item in result.values())
                 for k in union),fit_atoms=len(fit),member_counts={n:sum(x['inside'] for x in item.values())
                 for n,item in result.items()})
    return sites,fit,summary


def read_member(a,p,doc):
    name=p['molecule']
    folder=a.repaired/name
    rows=csvrows(folder/'ligand-map.csv')
    sol=csvrows(a.dry/name/'system-map.csv')
    x=accept.geo_coords(folder)
    offset=len(sol)-len(rows)
    info=doc['members'][name]
    require(info['geometry_thresholds']=='PASS' and info['summary']['pose_id']==p['pose_id'] and
            info['summary']['total_atoms']==len(x),'Wrong repair member')
    values=[D(r['resp2_e']) for r in rows] if doc['with_resp2'] else None
    check.mapped(rows,p,values,info['compiled']['markers']['decoded_reference_rows'])
    for j,r in enumerate(rows,offset):
        require(j+1==int(r['system_row']) and all(r[k]==sol[j][k] for k in
                ('atom','element','reference_row','parent_system')),'Solute identity mismatch')
    lig=(x[offset:len(sol)]-np.array(doc['box']['translation_nm']))*10
    require(np.max(abs(lig-p['xyz']))<5.1e-8,'Docking coordinates changed')
    validate_xyz(p['mol'],lig)
    return sol,rows,x


def stage_map(sol,selected,x):
    result=[]
    for r in sol:
        c=r['chain']
        j=int(r['local_row'])
        i=int(r['system_row'])
        if j in selected[c]:
            entry={k:r[k] for k in ('chain','resid','residue','atom','element','molecule_type',
                          'local_row','system_row','dump_index','reference_row')}
            entry.update(k_xyz=selected[c][j],**{a+'_nm':format(v,'.8f') for a,v in zip('xyz',x[i-1])})
            result.append(entry)
    return result


def stage_check(a,folder,p,data,doc,cfg,name,bases,marker,tools,verify):
    sol,rows,x=data
    member=p['molecule']
    source=a.repaired/member
    dest=folder/name
    if not verify:
        dest.mkdir()
    emit=lambda f,v:preview.emit(dest,f,v,verify)
    stage=cfg[name]
    selected=pt.selections(sol,stage)
    listed=stage_map(sol,selected,x)
    files=pt.inputs(source/'topol.top',name,selected)
    files['preview.mdp']=pt.mdp_text(cfg,name)
    for f,v in files.items():
        emit(f,v)
    emit('restraint-map.csv',listed)
    args=check.commands(bool(listed))
    emit('commands.json',dict(argv=args,marker_argv=args,marker_nonphysical=True,temporary_tpr=True,
         planned_input={'EM1':'repaired','EM2':'accepted EM1','EM3':'accepted EM2'}[name],
         compiled_input='repaired/ionized.gro',reference='repaired/ionized.gro' if listed else None,
         previous_endpoint_used=False,planned_steps=stage['nsteps'],compiled_steps=0,**FLAGS))
    params=pt.parameters(cfg,name)
    values=[D(r['resp2_e']) for r in rows] if doc['with_resp2'] else None
    outcomes={}
    for tag in ('static','markers'):
        probe=tag=='markers'
        if not verify:
            check.compile_only(tools,source,dest,files,marker if probe else None)
        out=dest/'markers' if probe else dest
        outcomes[tag]=check.audit(out,bases[tag],params,selected,sol,x,doc['box']['cell_nm'],p,rows,values,probe)
    main,test=outcomes.values()
    require(all(main[k]==test[k] for k in ('counts','atoms','cip','coordinates_sha256','ligand_AB_rows'))
            and test['decoded_reference_rows']==doc['members'][member]['compiled']['markers']['decoded_reference_rows'],
            'Marker and stage mismatch')
    counts=main['counts']
    require(sum(counts.values())==len(listed),'Restraint audit count mismatch')
    summary=dict(molecule=member,stage=name,pose_id=p['pose_id'],cip=str(main['cip']),
        atoms=main['atoms'],protein=stage['protein'],protein_k=stage['protein_k'],
        B=counts['B'],C=counts['C'],D=counts['D'],ligand=stage['ligand'],ligand_k=stage['ligand_k'],
        LIG=counts['L'],restrained=len(listed),hydrogens_restrained=0,solvent_restrained=0,
        emstep_nm=stage['emstep'],emtol=stage['emtol'],planned_steps=stage['nsteps'],compiled_steps=0,
        mapped=len(rows),mapped_H=sum(r['element']=='H' for r in rows),charge_status=doc['charge_status'],
        status='STATIC_PASS',convergence='NOT_EVALUATED')
    results=dict(summary=summary,**outcomes,**FLAGS)
    emit('checks.json',results)
    print(member,name,'STATIC_PASS',counts,'total',len(listed),'nsteps=0',flush=True)
    return results


def outputs(root,a,doc,poses,inputs,cfg,tools,verify):
    if not verify:
        root.mkdir(parents=True)
    emit=lambda f,v:preview.emit(root,f,v,verify)
    sites,fit,pockets=pocket(inputs,np.array(doc['box']['cell_nm']),cfg['pocket_A'])
    emit('pocket.csv',sites)
    emit('alignment.ndx',asm.index({'Pocket_Backbone':fit}))
    emit('protocol.json',cfg)
    record=dict(schema=SCHEMA,mode='3ABV B/C/D PREVIEW ONLY',repaired_sha256=sha(a.repaired/'manifest.json'),
        inputs=doc['inputs'],config=doc['config'],charge_status=doc['charge_status'],with_resp2=doc['with_resp2'],
        charge_proof=doc['charge_proof'],blockers=doc['blockers'],protocol=cfg,pocket=pockets,
        static_only=True,**FLAGS,members={})
    summary=[]
    mapping=[]
    for member,p in poses.items():
        sol,rows,x=inputs[member]
        source=a.repaired/member
        folder=root/member
        if not verify:
            folder.mkdir()
        local=local_sites(poses[doc['inputs']['reference']],p)
        preview.emit(folder,'orientations.csv',local,verify)
        for f in ('original-pose.sdf','original-atoms.csv'):
            repair.copy_checked(source/f,folder/f,verify)
        bases={tag:check.baseline(source/tag) for tag in ('static','markers')}
        marker=asm.topology_texts(doc['config'],p,a.draft/member,rows,True)[0]['ligand.itp']
        entry=dict(source_gro_sha256=sha(source/'ionized.gro'),source_ligand_sha256=sha(source/'ligand.itp'),
                   source_top_sha256=sha(source/'topol.top'),stages={})
        keys=[]
        for i,r in enumerate(rows):
            keys.append({k:r[k] for k in ('molecule','atom','element','member_row','source_row','reference_row',
                         'itp_row','system_row','dump_index','parent_row','parent_system','reference_parent',
                         'gas_file_row','water_file_row','resp2_e','charge_status')})
        for name in pt.STAGES:
            item=stage_check(a,folder,p,inputs[member],doc,cfg,name,bases,marker,tools,verify)
            summary.append(item['summary'])
            entry['stages'][name]=item
            for r,ref in zip(keys,item['markers']['decoded_reference_rows']):
                r[name+'_reference_row']=ref
        require(len({it['static']['coordinates_sha256'] for it in entry['stages'].values()})==1,
                'Stages used different preview coordinates')
        record['members'][member]=entry
        mapping+=keys
    emit('summary.csv',summary)
    emit('ligand-map.csv',mapping)
    emit('hydrogens.csv',[r for r in mapping if r['element']=='H'])
    emit('readiness.json',dict(static='PASS',charge_status=doc['charge_status'],blockers=doc['blockers'],
           previous_stage_endpoints=False,**FLAGS))
    return record


def run(a):
    verify=a.action=='verify'
    if verify:
        root=a.check
        saved=read(root/'manifest.json')
        require(saved['schema']==SCHEMA and sha(root/'manifest.json')==(root/'manifest.sha256').read_text().strip()
                and saved['files']==ligands.hashes(root),'Incomplete or changed P2.5.1 archive')
        cfg=pt.validate(read(root/'protocol.json'))
    else:
        cfg=pt.resolve(a)
        if a.action=='preview':
            root=a.out
            sources=[a.job.parent,a.dry,a.wet,a.audit,a.repaired,a.probe,a.previous,a.draft,a.analysis,a.charged]
            require(not root.exists() and all(p is None or p.resolve() not in root.resolve().parents for p in sources),
                    'Use a fresh output folder outside the inputs')
    doc=repair.run(argparse.Namespace(**dict(vars(a),action='verify',check=a.repaired)))
    require(doc['schema']==repair.SCHEMA and not doc['simulation_ready'] and doc['geometry_thresholds']=='PASS'
            and doc['with_resp2']==bool(a.analysis) and not doc['steps_executed'],'Verify repaired source')
    poses,_=load_poses(a.job)
    inputs={name:read_member(a,p,doc) for name,p in poses.items()}
    if a.action=='plan':
        counts={name:{k:{c:len(t) for c,t in pt.selections(sol,cfg[k]).items()} for k in pt.STAGES}
                for name,(sol,rows,x) in inputs.items()}
        print(json.dumps(dict(protocol=cfg,counts=counts,blockers=doc['blockers'],
            pocket=pocket(inputs,np.array(doc['box']['cell_nm']),cfg['pocket_A'])[2],**FLAGS),indent=2))
        return
    tools=None
    if not verify:
        gmx=binary(a.gmx,['gmx','gmx_mpi'])
        lib=rec.library(gmx,a.gmxlib)
        force=doc['config']
        require(rec.selected_ff(lib,force['ff'],force['water'])[1]==read(a.repaired/'receptor/forcefield.json'),
                'Force field or water library changed')
        tools=gmx,lib
    record=outputs(root,a,doc,poses,inputs,cfg,tools,verify)
    require(doc['files']==ligands.hashes(a.repaired),'Repaired input changed during processing')
    record['files']=ligands.hashes(root)
    require(not any(Path(f).suffix.lower() in ('.tpr','.trr','.xtc','.edr','.cpt','.chk') for f in record['files']),
            'Unexpected simulation or quantum artifact')
    if verify:
        require(saved==record,'P2.5.1 revalidation differs')
    else:
        save(root/'manifest.json',record)
        save(root/'manifest.sha256',sha(root/'manifest.json')+'\n')
    print('P2.5.1',a.action,'STATIC_PASS',doc['blockers'],'NO ENERGY OR MD',flush=True)
    return record


def parser():
    cli=argparse.ArgumentParser(description=__doc__)
    sub=cli.add_subparsers(dest='action',required=True)
    for action in ('plan','preview','verify'):
        p=sub.add_parser(action)
        for key in ('pdb','job','draft','probe','dry','wet','audit','repaired','amber-home','analysis','charged'):
            p.add_argument('--'+key,type=Path,required=key not in ('amber-home','analysis','charged'))
        p.add_argument('--from',dest='previous',type=Path,required=True)
        if action=='verify':
            p.add_argument('--check',type=Path,required=True)
        else:
            p.add_argument('--config',type=Path,help='YAML or JSON overrides')
            p.add_argument('--mdp',action='append',default=[],metavar='EM1=FILE',help='EM settings fragment')
            p.add_argument('--set',action='append',dest='overrides',default=[],metavar='EM2.protein_k=250')
        if action=='preview':
            p.add_argument('--out',type=Path,required=True)
            p.add_argument('--gmx')
            p.add_argument('--gmxlib',type=Path)
    return cli


if __name__=='__main__':
    try:
        run(parser().parse_args())
    except Exception as exc:
        sys.exit('P2.5.1 REVIEW: '+str(exc))

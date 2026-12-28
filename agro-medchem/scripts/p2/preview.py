"""P2.4.1/2. Dry 3ABV B/C/D preview with independent topology and atom checks. No simulation."""
import argparse,sys
from pathlib import Path
import numpy as np
import ligands,charges,topology
import receptor24 as rec, assembly24 as asm, static24 as st
from mw import save,read,sha,require,table,scratch
from poses import load_poses,local_sites,validate_xyz
from stereo_map import labels
from gaussian_io import binary

SCHEMA='agro-dry-preview-1'


def upstream(a):
    doc=charges.run(argparse.Namespace(action='verify',job=a.job,draft=a.draft,previous=a.previous,
            check=a.probe,amber_home=a.amber_home,analysis=None))
    require(doc['mode']=='probe' and not doc['real_charges'] and not doc['simulation_ready']
            and doc['parameters']['profile']=='GAFF 2.2.30','Need matched P2.3 probe + GAFF 2.2.30')
    poses,proof=load_poses(a.job)
    for p in poses.values():
        require(p['charge']==0,'Preview supports neutral ligands only')
        local_sites(poses[proof['reference']],p)
    hashes=dict(raw_sha256=sha(a.pdb),protein_sha256=sha(a.job.parent/'md/protein.pdb'),
            job_sha256=proof['job_sha256'],probe_sha256=sha(a.probe/'manifest.json'),
            draft_sha256=sha(a.draft/'manifest.json'),p22_sha256=sha(a.previous/'manifest.json'),
            reference=proof['reference'],nitrogen=doc['parameters']['policy'])
    return poses,hashes


def emit(folder,file,value,verify):
    path=folder/file
    if isinstance(value,list) and not value:
        require(not path.exists(),'Unexpected table '+file)
        return
    write=table if file.endswith('.csv') else save
    if verify:
        with scratch('expected24_') as wd:
            write(wd/file,value)
            require(sha(wd/file)==sha(path),'Regenerated file differs: '+str(path))
    else:
        write(path,value)


def one(root,a,cfg,prot,p,tools,verify):
    name=p['molecule']
    folder=root/name
    if not verify:
        folder.mkdir()
    src=a.draft/name
    rows=asm.merged_rows(prot,p,src,a.probe)
    offset=len(prot['rows'])
    texts=[asm.topology_texts(cfg,p,src,rows,x) for x in (False,True)]
    for f,data in texts[0][0].items():
        emit(folder,f,data,verify)
    pdb,gro,system=asm.coordinates(prot,p,rows)
    emit(folder,'complex.gro',gro,verify)
    emit(folder,'complex.pdb',pdb,verify)
    emit(folder,'system-map.csv',system,verify)
    names,xyz=topology.gro(folder/'complex.gro',8)
    require(names==[r['atom'] for r in system] and
        np.max(abs(xyz-np.vstack([prot['xyz'],p['xyz']])))<5.01e-8,'GRO precision or order lost')
    validate_xyz(p['mol'],xyz[offset:])
    nearby,residues,distances,contacts=asm.pocket(prot,p,cfg['binding_A'])
    emit(folder,'contacts-under-2A.csv',contacts,verify)
    groups={'System':list(range(1,len(system)+1))}
    groups.update({'Chain_'+x['chain']:list(range(x['first'],x['last']+1)) for x in prot['summary']})
    groups.update(Protein=list(range(1,offset+1)),LIG=[r['system_row'] for r in rows],
                  LIG_Heavy=[r['system_row'] for r in rows if r['element']!='H'],
                  Protein_LIG=groups['System'],Binding_site=nearby)
    keys=cfg['key']
    if keys:
        bysite={r['site']:r for r in prot['residues']}
        require(set(keys)<=set(bysite),'Unknown key residue. Use chain:original-number')
        groups['Key_residues']=[r['system_row'] for r in prot['rows'] if r['chain']+':'+str(r['resid']) in keys]
    emit(folder,'index.ndx',asm.index(groups),verify)
    if not verify:
        st.compile_static(root,name,cfg,tools,texts[1][0]['ligand.itp'])
    checks=st.replay(folder/'static',cfg,prot,p,rows,texts)
    require(checks['markers']['ligand_offset']==offset==checks['zero']['ligand_offset'],'Ligand offset changed')
    for row,j in zip(rows,checks['markers']['decoded_reference_rows']):
        row['decoded_reference_row']=j
        require(int(row['reference_row'])==j and not row['resp2_e'],'Reference row recovery failed')
    emit(folder,'ligand-map.csv',rows,verify)
    summary=dict(molecule=name,pose_id=p['pose_id'],cip=str(labels(p['mol'])),protein_atoms=offset,
         ligand_atoms=len(rows),ligand_H=sum(r['element']=='H' for r in rows),first=offset+1,last=len(system),
         net_dry_e=sum(x['charge_e'] for x in prot['summary']),shortest_A=contacts[0]['distance_A'] if contacts else '',
         static_checks='PASS',charges='WAITING_RESP2',review='PARAMETERS AND CONTACTS',simulation_ready=False)
    record=dict(summary=summary,heavy_by_chain_A=distances,pocket=residues,short_contacts=contacts,
                evidence=checks,static_only=True)
    emit(folder,'checks.json',record,verify)
    print(name,summary['cip'],offset+1,len(system),'Static readback OK. WAITING_RESP2',flush=True)
    return record,rows


def run(a):
    verify=a.action=='verify'
    if a.action=='options':
        gmx=binary(a.gmx,['gmx','gmx_mpi'])
        return rec.options(rec.library(gmx,a.gmxlib))
    root=a.check if verify else a.out
    if verify:
        require(sha(root/'manifest.json')==(root/'manifest.sha256').read_text().strip(),'Modified manifest')
        stored=read(root/'manifest.json')
        require(stored['schema']==SCHEMA and stored['files']==ligands.hashes(root),
                'Changed preview tree, missing files or extra data')
        cfg=stored['config']
        tools=None
    else:
        require(not root.exists() and all(path.resolve() not in root.resolve().parents
                for path in [a.job.parent,a.previous,a.draft,a.probe]),'Use new output outside the inputs')
        gmx=binary(a.gmx,['gmx','gmx_mpi'])
        lib=rec.library(gmx,a.gmxlib)
        tools=gmx,lib
        local,engine=rec.selected_ff(lib,a.ff,a.water)
    poses,hashes=upstream(a)
    clean=rec.source(a.job,a.pdb)
    receptor=root/'receptor'
    if not verify:
        require(.5<=a.padding<=10 and .5<=a.binding<=15,'Invalid padding (nm) or binding radius (A)')
        cfg=dict(ff=a.ff,water=a.water,box=a.box,padding_nm=a.padding,binding_A=a.binding,
            key=sorted(set(a.key)),histidines=rec.choices(clean,a.his))
        root.mkdir(parents=True)
        save(root/'options.json',rec.options(lib))
        rec.prepare(receptor,clean,gmx,lib,cfg)
        save(receptor/'project.itp',local)
        save(receptor/'forcefield.json',engine)
    else:
        require(cfg['ff'] in rec.FF and cfg['box'] in rec.BOX and cfg['water'] in rec.WATER
                and cfg['histidines']==rec.choices(clean,[k+'='+v for k,v in cfg['histidines'].items()]),
                'Wrong preview configuration')
        require(stored['inputs']==hashes,'Different input evidence')
    prot=rec.audit(receptor,clean,cfg['histidines'])
    spans,edge=asm.dimensions(prot,poses,cfg['padding_nm'])
    if verify:
        require(cfg['edge_nm']==edge and cfg['diameters_nm']==spans,'Wrong common cell')
    cfg.update(edge_nm=edge,diameters_nm=spans)
    for file,rows in [('protein-map',prot['rows']),('residues',prot['residues']),('chains',prot['summary']),
                     ('histidines',[r for r in prot['residues'] if r['residue']=='HIS']),
                     ('cysteines',[r for r in prot['residues'] if r['residue']=='CYS']),
                     ('short-HH',asm.protein_contacts(prot))]:
        emit(receptor,file+'.csv',rows,verify)
    doc=dict(schema=SCHEMA,inputs=hashes,config=cfg,mode='3ABV BCD dry preview',chains=prot['summary'],
         charge_status='WAITING_RESP2',parameters='REVIEW_PARAMETERS',coordinates='unshifted, unsolvated',
         simulation_ready=False,steps_executed=0,mdrun=False,gaussian=False,water_count=0,ion_count=0,members={})
    results=[]
    for name,p in poses.items():
        entry,rows=one(root,a,cfg,prot,p,tools,verify)
        doc['members'][name]=entry
        results.extend(rows)
    emit(root,'summary.csv',[r['summary'] for r in doc['members'].values()],verify)
    emit(root,'ligand-map.csv',results,verify)
    emit(root,'hydrogens.csv',[r for r in results if r['element']=='H'],verify)
    emit(root,'type-map.csv',[dict(original=t,preview='PYD_'+t) for t in sorted({r['gaff2_type'] for r in results})],verify)
    doc['files']=ligands.hashes(root)
    if verify:
        require(doc==stored,'Preview evidence differs')
    else:
        save(root/'manifest.json',doc)
        save(root/'manifest.sha256',sha(root/'manifest.json')+'\n')
    print(a.action,'3ABV BCD preview only. No solvation, MD or Gaussian.')
    return doc


def parser():
    cli=argparse.ArgumentParser(description=__doc__)
    sub=cli.add_subparsers(dest='action',required=True)
    for action in ('options','preview','verify'):
        p=sub.add_parser(action)
        if action!='verify':
            p.add_argument('--gmx')
            p.add_argument('--gmxlib',type=Path)
        if action=='options':
            continue
        for k in ('pdb','job','draft','probe','amber-home'):
            p.add_argument('--'+k,type=Path,required=k!='amber-home')
        p.add_argument('--from',dest='previous',type=Path,required=True)
        if action=='preview':
            p.add_argument('--out',type=Path,required=True)
            for key,values in [('ff',rec.FF),('box',rec.BOX),('water',rec.WATER)]:
                p.add_argument('--'+key,choices=values,default=values[0])
            p.add_argument('--padding',type=float,default=1.2,help='nm, temporary validation cell only')
            p.add_argument('--binding',type=float,default=5.,help='Heavy atom site cutoff, angstroms')
            p.add_argument('--his',action='append',default=[],help='Repeatable. Example B:216=HIE')
            p.add_argument('--key',action='append',default=[],help='Repeatable. Example B:173')
        else:
            p.add_argument('--check',type=Path,required=True)
    return cli


if __name__=='__main__':
    try:
        a=parser().parse_args()
        result=run(a)
        if a.action=='options':
            import json
            print(json.dumps(result,indent=2))
    except Exception as e:
        sys.exit('P2.4 REVIEW: '+str(e))

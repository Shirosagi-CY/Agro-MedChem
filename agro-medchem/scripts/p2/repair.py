"""P2.4.5 protected structural repair from a validated P2.4.4 preview, without dynamics."""
from pathlib import Path
from decimal import Decimal as D
import argparse,sys,shutil
import numpy as np
import accept,ligands,placement245 as pl,quality244 as qc
import preview as drycli,static243 as ev,static24 as st,assembly24 as asm
import receptor24 as rec,geometry243 as geo
from mw import require,read,save,sha,scratch
from gaussian_io import binary
from poses import csvrows,load_poses,validate_xyz
from stereo_map import labels,placed,stereo

SCHEMA='agro-3abv-repair-1'
TITLE='P2.4.5 | GEOMETRY REPAIR | MODE B | PREVIEW ONLY | NO MD'


def copy_checked(src,dst,verify):
    if not verify:
        require(not dst.exists(),'Use a fresh output tree')
        shutil.copyfile(src,dst)
    require(sha(src)==sha(dst),'Changed protected input '+str(dst))


def pdb_text(src,original_frame,edited):
    out=[]
    matched=set()
    for line in src.read_text('ascii').splitlines():
        if line.startswith('TITLE'):
            line='TITLE     '+TITLE+' | original docking frame'
        if line.startswith('ATOM  '):
            i=int(line[6:11])-1
            if i in edited:
                line=line[:30]+''.join(f'{q:8.3f}' for q in original_frame[i])+line[54:]
                matched.add(i)
        out.append(line)
    require(matched==edited,'Missing PDB atoms in edit log')
    return '\n'.join(out)+'\n'


def allowed(original,final,solute,changes,translations,k,nw):
    """Whitelist atom identities and verify every motion, including all waters and ions."""
    n=len(solute)
    end=n+k*nw
    ids=set()
    for r in changes:
        i=r['system_row']-1
        a=solute[i]
        require(i not in ids and i>=0 and a['chain']!='L' and pl.site(a)==r['site'] and
            a['atom']==r['atom'] and a['parent_system']==r['parent_system'],'Changed atom identity')
        if a['element']!='H':
            require(pl.site(a)=='B:GLU247' and a['atom'] in ('OC1','OC2'),'Unexpected heavy atom edit')
        for arr,tag in [(original,'before'),(final,'after')]:
            point=np.array([r[key+'_'+tag+'_A'] for key in 'xyz'])
            require(np.max(abs(arr[i]-point))<1.e-8,'Edit coordinates inconsistent')
        ids.add(i)
    delta=final-original
    require(set(np.flatnonzero(np.max(abs(delta[:n]),axis=1)>1.e-8))==ids,'Unlisted solute motion')
    require(np.max(abs(delta[end:]))<1.e-8,'Ions moved')
    expected=np.zeros((nw,3))
    seen=set()
    for row in translations:
        j=row['water_number']-1
        require(j not in seen and 0<=j<nw and row['oxygen_row']==n+k*j+1 and
                row['last_site']==n+k*(j+1),'Invalid water identity')
        expected[j]=[row[key+'_A'] for key in ('dx','dy','dz')]
        require(0<np.linalg.norm(expected[j])<=1.200001,'Excessive solvent translation')
        seen.add(j)
    require(np.max(np.abs(delta[n:end].reshape(nw,k,3)-expected[:,None,:]))<1.e-8,
            'Water split, permuted, distorted or moved without a record')
    return ids


def remeasure(rows,xyz,mat):
    inv=np.linalg.inv(mat)
    result=[]
    for row in rows:
        d=xyz[int(row['i'])-1]-xyz[int(row['j'])-1]
        after=float(np.linalg.norm(d-np.rint(d@inv)@mat))
        result.append(dict(scope=row['scope'],i=row['i'],atom_i=row['atom_i'],j=row['j'],atom_j=row['atom_j'],
            periodic=row['periodic'],before_A=row['distance_A'],after_A=round(after,6),
            threshold_A=row['threshold_A'],cleared=after>=float(row['threshold_A'])))
    return result


def marker_check(folder,a,cfg,p,rows,tools,verify):
    # Separate marker-only preprocessing in scratch. Never write ID tags into the output ITP.
    dest=folder/'markers'
    if not verify:
        dest.mkdir()
    commands=[['grompp','-f','test.mdp','-c','ionized.gro','-p','topol.top','-pp','test.pp.top','-o','test.tpr'],
              ['dump','-s','test.tpr']]
    mdp=st.MDP+'\nld-seed = 245\ncoulombtype = PME\n'
    drycli.emit(dest,'test.mdp',mdp,verify)
    drycli.emit(dest,'commands.json',dict(argv=commands,nonphysical=True,mdrun=False,nsteps=0),verify)
    if not verify:
        gmx,lib=tools
        with scratch('markers245_') as tmp:
            wd=tmp/'member'
            wd.mkdir()
            (tmp/'receptor').mkdir()
            for f in (folder.parent/'receptor').glob('*.itp'):
                shutil.copyfile(f,tmp/'receptor'/f.name)
            for f in ('ionized.gro','topol.top','posre_lig.itp','ligand_types.itp'):
                shutil.copyfile(folder/f,wd/f)
            marker=asm.topology_texts(cfg,p,a.draft/p['molecule'],rows,True)[0]['ligand.itp']
            save(wd/'ligand.itp',marker)
            save(wd/'test.mdp',mdp)
            save(dest/'grompp.log',rec.execute(gmx,lib,commands[0],wd))
            ev.archive(dest/'expanded.txt.gz',(wd/'test.pp.top').read_text('utf8',errors='replace'))
            ev.archive(dest/'dump.txt.gz',rec.execute(gmx,lib,commands[1],wd))
    ev.check_log((dest/'grompp.log').read_text('utf8'),0)
    dump=ev.archive(dest/'dump.txt.gz')
    accept.check_method(dump)
    return dump,ev.archive(dest/'expanded.txt.gz')


def compile_checks(a,folder,p,rows,tools,verify,source,meta,m,xyz,real):
    name=p['molecule']
    inventory=accept.inventory(folder,source,meta)
    values=[D(r['resp2_e']) for r in rows] if real else None
    results={}
    for mode in ('zero','markers'):
        target='reconstructed' if mode=='zero' and real else mode
        if mode=='zero':
            dump,expanded=accept.static(folder,folder,tools,verify)
        else:
            dump,expanded=marker_check(folder,a,source['config'],p,rows,tools,verify)
        check=ev.inspect(dump,expanded,mode,a.dry/name,p,rows,inventory,xyz,m,0,
                         values if mode=='zero' else None)
        for key,old in meta[target].items():
            if key!='max_dump_delta_nm':
                require(check[key]==old,'Changed compiled parameter: '+key)
        results[target]=check
        if mode=='zero':
            parts=ev.blocks(dump)
        del dump,expanded
    return parts,results


def repair_member(a,src,source,report,root,p,tools,verify):
    name=p['molecule']
    wet=src/name
    out=root/name
    if not verify:
        out.mkdir()
    emit=lambda f,data:drycli.emit(out,f,data,verify)
    copy=lambda f:copy_checked(wet/f,out/f,verify)
    for f in ['topol.top','ligand.itp','posre_lig.itp','ligand_types.itp','index.ndx','system-map.csv.gz']:
        copy(f)
    for f in ('pose.sdf','atoms.csv'):
        copy_checked(a.job.parent/'md'/name/f,out/('original-'+f),verify)
    prior=a.audit/name
    meta=source['members'][name]
    pre=report['members'][name]
    summary=meta['summary']
    k=source['config']['water_sites']
    nw=summary['water_after']
    n=summary['dry_atoms']
    end=n+k*nw
    m=np.array(source['box']['cell_nm'])
    mat=m*10.
    shift=np.array(source['box']['translation_nm'])
    raw=(wet/'ionized.gro').read_text('ascii').splitlines()
    old=geo.coords(raw[2:-1],8)*10.
    solute=csvrows(a.dry/name/'system-map.csv')
    offset=summary['first']-1
    rows=csvrows(prior/'ligand-map.csv')
    require(n==len(solute)==offset+len(rows) and len(old)==summary['final_atoms'],'Bad molecular layout')
    names=[qc.description(s,i,solute) for i,s in enumerate(raw[2:-1])]
    parts=ev.blocks(ev.archive(prior/'static/dump.txt.gz'))
    moved=old.copy()
    moved[:n],edits,hh=pl.protein(old[:n],solute,parts)
    _,_,_,ignore=qc.bonded(parts,moved,solute,names,old)
    before=csvrows(prior/'short-contacts.csv') if (prior/'short-contacts.csv').is_file() else []
    require(len(before)==pre['geometry']['close_pairs'],'Wrong contact inventory')
    intermediate=qc.scan(moved,mat,solute,names,ignore,k,nw)
    final,waters,iterations,exceptions=pl.water_shifts(moved,mat,n,k,nw,solute,intermediate)
    edited=allowed(old,final,solute,edits,waters,k,nw)
    del parts
    # Unchanged records retain the exact strings and all GRO serial wrap points.
    edited_all=edited|{i for w in waters for i in range(w['oxygen_row']-1,w['last_site'])}
    output=raw.copy()
    output[0]=TITLE+' | '+source['charge_status']+' | '+name
    for i in edited_all:
        output[i+2]=raw[i+2][:20]+''.join(f'{v/10:13.8f}' for v in final[i])
    emit('ionized.gro','\n'.join(output)+'\n')
    fresh=(out/'ionized.gro').read_text('ascii').splitlines()
    require(raw[offset+2:n+2]==fresh[offset+2:n+2] and raw[end+2:]==fresh[end+2:] and
            all(r[:20]==s[:20] for r,s in zip(raw[1:],fresh[1:])),'Solute IDs, ligand, ions or box changed')
    xyz=geo.coords(fresh[2:-1],8)
    fixed=xyz*10.
    allowed(old,fixed,solute,edits,waters,k,nw)
    ligand=fixed[offset:n]-shift*10
    error=float(np.max(abs(ligand-p['xyz'])))
    require(error<5.1e-8,'Docking coordinates differ after undoing common translation')
    validate_xyz(p['mol'],ligand)
    cip=labels(stereo(placed(p['mol'],ligand)))
    require(cip==labels(p['mol']),'CIP mismatch')
    emit('complex.pdb',pdb_text(a.dry/name/'complex.pdb',fixed[:n]-shift*10,edited))
    emit('protein-edits.csv',edits)
    emit('protein-HH.csv',hh)
    emit('water-translations.csv',waters)
    parts,compiled=compile_checks(a,out,p,rows,tools,verify,source,meta,m,xyz,report['with_resp2'])
    cov,issues,orient,ignore=qc.bonded(parts,fixed,solute,names,old)
    water=qc.water_geometry(parts,fixed,n,k,nw)
    after=qc.scan(fixed,mat,solute,names,ignore,k,nw)
    compare=remeasure(before,fixed,mat)
    require(not after and all(r['cleared'] for r in compare),'Residual short contact, manual review required')
    require(not issues and water['flagged_waters']==0,'Residual bonded geometry flag')
    require(cov['hydrogen_parents']==pre['geometry']['hydrogen_parents'] and
            cov['orientations']==pre['geometry']['orientations'],'Hydrogen or local orientation check incomplete')
    emit('contact-comparison.csv',compare)
    emit('orientation.csv',orient)
    emit('residual-contacts.csv',after)
    emit('residual-geometry.csv',issues)
    newbox=geo.image_check(xyz[:n],m,source['box']['padding_nm'])
    ions=csvrows(wet/'ion-replacements.csv')
    distances,watch=geo.contacts(xyz[:n],xyz[n:],ions,k,m,solute,meta.get('pocket',read(a.dry/name/'checks.json')['pocket']),
                                 source['config']['rmin_nm'])
    emit('ion-replacements.csv',ions)
    emit('water-contacts.csv',watch)
    keyrows=[]
    for r,i in zip(rows,compiled['markers']['decoded_reference_rows']):
        j=int(r['system_row'])-1
        require(j==int(r['member_row'])-1+offset and int(r['accepted_reference_row'])==int(r['reference_row'])==i
                and bool(r['resp2_e'])==report['with_resp2'],'Bad charge or reference row')
        r.update(repaired_system_row=j+1,repaired_reference_row=i,position_unchanged=True)
    emit('ligand-map.csv',rows)
    lengths=qc.parameterized(parts,'BONDS','b0A')
    bmap={tuple(sorted(pair)):v*10. for pair,v in zip(*lengths)}
    for row in csvrows(prior/'geometry-flags.csv'):
        require(row['metric']=='bond_A','Non-bonded issue in repair targets')
        i,j=[int(t)-1 for t in row['rows'].split('-')]
        b=bmap[tuple(sorted((i,j)))]
        length=float(np.linalg.norm(fixed[i]-fixed[j]))
        require(abs(length-b)<.000001,'Repaired length not at the compiled target')
        keyrows.append(dict(rows=row['rows'],atoms=row['atoms'],before_A=row['actual'],
                            equilibrium_A=round(float(b),7),after_A=round(length,7)))
    emit('bond-comparison.csv',keyrows)
    items=dict(molecule=name,pose_id=p['pose_id'],cip=str(cip),total_atoms=len(xyz),net_e=summary['net_e'],
        ligand_rows=len(rows),ligand_H=summary['ligand_H'],first=offset+1,last=n,waters=nw,
        protein_atoms_changed=len(edits),waters_translated=len(waters),max_shift_A=max([r['shift_A'] for r in waters] or [0]),
        bond_flags_before=pre['geometry']['bond_flags'],bond_flags_after=cov['bond_flags'],
        close_before=len(before),close_after=len(after),periodic_before=pre['geometry']['across_boundary'],
        periodic_after=sum(r['periodic'] for r in after),HH_under_1_8_before=sum(r['before_A']<1.8 for r in hh),
        HH_under_1_8_after=sum(r['under_1_8_A'] for r in hh),ligand_gro_equal=True,ligand_inverse_error_A=round(error,11),
        charge_status=source['charge_status'],simulation_ready=False)
    result=dict(summary=items,bonded=cov,water=water,periodic=newbox,distances=distances,
        extra_clearance_limits=exceptions,translation_passes=iterations,compiled=compiled,
        steps_executed=0,mdrun=False,geometry_thresholds='PASS',review='REVIEW_STRUCTURE')
    emit('checks.json',result)
    print(name,'bond flags',len(keyrows),'-> 0, short contacts',len(before),'-> 0, waters translated',
          len(waters),'all ligand rows preserved',flush=True)
    return result,rows,edits,hh,xyz[:offset]


def run(a):
    verify=a.action=='verify'
    root=a.check if verify else a.out
    if verify:
        saved=read(root/'manifest.json')
        require(sha(root/'manifest.json')==(root/'manifest.sha256').read_text().strip()
                and saved['schema']==SCHEMA and saved['files']==ligands.hashes(root),
                'Incomplete or changed repair archive')
    else:
        inputs=(a.job.parent,a.dry,a.wet,a.probe,a.draft,a.previous,a.audit,a.analysis,a.charged)
        require(not root.exists() and all(p is None or p.resolve() not in root.resolve().parents for p in inputs),
                'Use a new output directory outside the inputs')
    # Always replay the complete P2.4.4 chain, including the verified charge delivery when present.
    report=accept.run(argparse.Namespace(**dict(vars(a),action='verify',check=a.audit)))
    require(report['schema']==accept.SCHEMA and report['verification']=='PASS' and
        report['with_resp2']==bool(a.analysis) and not report['simulation_ready'],'Wrong P2.4.4 source')
    src=a.audit/'rebuilt' if report['with_resp2'] else a.wet
    source=read(src/'manifest.json')
    require(sha(src/'manifest.json')==report['source_sha256'] and
        source['charge_status']==report['charge_status'],'Wrong geometry or charge version')
    cfg=source['config']
    tools=None
    if not verify:
        gmx=binary(a.gmx,['gmx','gmx_mpi'])
        lib=rec.library(gmx,a.gmxlib)
        _,ff=rec.selected_ff(lib,cfg['ff'],cfg['water'])
        require(ff==read(src/'receptor/forcefield.json'),'Force field differs from upstream')
        tools=gmx,lib
    receptor=root/'receptor'
    if not verify:
        receptor.mkdir(parents=True)
    for f in sorted((src/'receptor').iterdir()):
        if f.suffix=='.itp' or f.name in ['forcefield.json','chains.csv','residues.csv','cysteines.csv','histidines.csv']:
            copy_checked(f,receptor/f.name,verify)
    poses,_=load_poses(a.job)
    record=dict(schema=SCHEMA,mode='3ABV B/C/D protected geometry repair',audit_sha256=sha(a.audit/'manifest.json'),
        inputs=report['inputs'],source_sha256=report['source_sha256'],charge_proof=report['charge_proof'],
        charge_status=report['charge_status'],with_resp2=report['with_resp2'],thresholds=qc.LIMITS,
        config=cfg,box=report['box'],salt=report['salt'],geometry_thresholds='PASS',structure='REVIEW',
        blockers=report['blockers'],simulation_ready=False,gaussian=False,steps_executed=0,mdrun=False,members={})
    mapped=[]
    common=None
    for name,p in poses.items():
        item,rows,edits,hh,x=repair_member(a,src,source,report,root,p,tools,verify)
        record['members'][name]=item
        mapped+=rows
        if common is None:
            common=x.copy()
            old=csvrows(src/'receptor/protein-map.csv')
            require(len(old)==len(x),'Shared receptor count mismatch')
            edited={r['system_row']-1 for r in edits}
            original_frame=(x-np.array(source['box']['translation_nm']))*10.
            for i,r in enumerate(old):
                for axis,val in zip('xyz',original_frame[i]):
                    key=axis+'_A'
                    r['before_'+key]=r[key]
                    if i in edited:
                        r[key]=format(val,'.7f')
                r['repaired']=i in edited
            drycli.emit(receptor,'protein-map.csv',old,verify)
            drycli.emit(receptor,'protein.pdb',pdb_text(a.dry/'receptor/protein.pdb',original_frame,edited),verify)
            drycli.emit(receptor,'short-HH.csv',[r for r in hh if r['under_1_8_A']],verify)
        else:
            require(np.array_equal(x,common),'Shared protein differs between ligands')
    for key,rows in [('summary',[m['summary'] for m in record['members'].values()]),('ligand-map',mapped),
                     ('hydrogens',[r for r in mapped if r['element']=='H'])]:
        drycli.emit(root,key+'.csv',rows,verify)
    drycli.emit(root,'readiness.json',{k:record[k] for k in ('charge_status','geometry_thresholds',
            'structure','blockers','simulation_ready','gaussian','steps_executed','mdrun')},verify)
    record['files']=ligands.hashes(root)
    require(not any(Path(f).suffix.lower() in ('.tpr','.trr','.xtc','.edr','.cpt') for f in record['files']),
            'Unexpected simulation input or output')
    if verify:
        require(saved==record,'Repair evidence differs')
    else:
        save(root/'manifest.json',record)
        save(root/'manifest.sha256',sha(root/'manifest.json')+'\n')
    print('P2.4.5',a.action,'thresholds PASS.',', '.join(record['blockers']),'NO MD',flush=True)
    return record


def parser():
    cli=argparse.ArgumentParser(description=__doc__)
    sub=cli.add_subparsers(dest='action',required=True)
    for action in ('preview','verify'):
        p=sub.add_parser(action)
        for key in ('pdb','job','draft','probe','dry','wet','audit','amber-home','analysis','charged'):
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
        sys.exit('P2.4.5 REVIEW: '+str(exc))

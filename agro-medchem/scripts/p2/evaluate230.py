"""P2.2.2. Full GAFF 2.2.30 rebuild, LEaP controls and protected GROMACS drafts. No MD."""
from pathlib import Path
import argparse,sys,subprocess,shutil
import ligands
from mw import require,save,sha,read,table,scratch,Review
from gaussian_io import binary
from poses import local_sites,csvrows
from stereo_map import labels
import topology as top
import gaff,parmchk,comparison,ambercheck
import gaff230 as ff
import leap_top as lt
import sites230 as sites

SCHEMA='agro-p222-1'


def draft(folder,p,atoms,at,entries,mode):
    top.write_draft(folder,p,atoms,at,entries)
    for name in ['ligand.top','ligand.itp','posre_lig.itp','ligand_types.itp']:
        path=folder/name
        s=path.read_text('utf8')
        require(s.startswith(top.HEADER),'Unexpected P2 draft header')
        s='; P2.2.2 GAFF 2.2.30 | '+mode+' | REVIEW_PARAMETERS | WAITING_RESP2 | NO PRODUCTION USE\n'+s[len(top.HEADER):]
        if name=='ligand.top':
            require('1 2 yes 0.5 0.8333\n' in s,'Wrong 1-4 policy')
            s=s.replace('1 2 yes 0.5 0.8333\n','1 2 yes 0.5 0.833333333333\n')
        with path.open('w',encoding='utf8',newline='\n') as handle:
            handle.write(s)


def atom_rows(p,folder,order,types,old,reference):
    rows=[]
    original=csvrows(old/'atom-map.csv')
    refmap={r['member_row']:r['reference_row'] for r in p['rows']}
    require(len(original)==len(types)==len(order),'Atom count changed')
    for j,r in enumerate(p['rows'],1):
        require(original[j-1]['reference_row']==str(r['reference_row']) and
                original[j-1]['member_row']==str(j) and not r['resp2_e'],'Unexpected reference map')
        if r['element']=='H':
            require([r['parent_row']]==p['near'][j] and refmap[r['parent_row']]==r['reference_parent']
                    and [r['reference_parent']]==reference['near'][r['reference_row']],'Wrong H parent')
        rows.append(dict(r,sobtop_row=order.index(j)+1,atomtype_row=j,amber_row=j,itp_row=j,gro_row=j,
                         gaff2_type=types[j-1],old_type=original[j-1]['gaff2_type']))
    ligands.roundtrip(rows)
    return rows


def check_order(folder,p,types,tool,entries,patches):
    native={}
    logs={}
    for stage in sites.STAGES:
        root=folder/'leap'/stage
        expected=patches[stage]
        if expected:
            require((root/'extra.frcmod').read_text('ascii')==expected,'Wrong branch input')
        else:
            require(not (root/'extra.frcmod').exists(),'Unexpected parameters in library branch')
        native[stage],logs[stage]=lt.inspect(root,p,types,tool['lib'],tool['masses'],entries)
    return native,logs


def chemistry(folder,p,src,tool,mode,verify=False):
    types=[s.strip() for s in (folder/'raw/types.txt').read_text('ascii').splitlines()]
    bonds={(a,b):v for a,b,v in read(folder/'conversion.json')['bond_orders']}
    require((folder/'lig.mol2').read_text('ascii')==(src/'lig.mol2').read_text('ascii'),
            'Input Tripos MOL2 differs from validated P2.2')
    for path in [folder/'typed.ac',folder/'raw/typed.ac']:
        parmchk.validate_ac(path,p,types,bonds)
    order,_,atoms,at,entries=top.read_raw(folder,p,types)
    lib=tool['lib']
    top.audit(p,types,atoms,at,entries,lib)
    full,extra=parmchk.run(tool['exe']['parmchk2'],tool['env'],folder/'typed.ac',folder) if not verify else \
               ambercheck.frcmod.read_pair(folder)
    comparisons,centers,series,signature=comparison.compare(p,types,at,entries,lib,tool['flags'],full,extra)
    require(all(r['section']=='IMPROPER' or r['status'] in ambercheck.OK for r in comparisons),
            'Unexpected non-improper parameter mismatch, stop for separate assessment')
    patches,expected=sites.overrides(p,types,centers,folder/'supplement.frcmod')
    if not verify:
        for stage in sites.STAGES:
            ff.assemble(tool,folder,stage,patches[stage])
        tests=ambercheck.probe_orders(p,types,lib,tool['exe']['parmchk2'],tool['env'],folder,centers)
    else:
        tests=[]
        stored={int(r['center_row']):r for r in csvrows(folder.parent/'improper-centers.csv')
                if r['molecule']==p['molecule']}
        for c in centers:
            c['source_sensitive']=stored[c['center_row']]['source_sensitive']
    native,logs=check_order(folder,p,types,tool,entries,patches)
    for stage,log in logs.items():
        require(set(log['unassigned'])=={c['center_row'] for c in centers if c['center_row'] not in native[stage]},
                'Mismatch between LEaP log and actual missing centers')
    summary=sites.audit(p,types,centers,native,expected,mode)
    adjusted=sites.gromacs_terms(native[mode],entries,native['library'])
    top.coverage(p,adjusted)
    # Adopt one internally consistent Amber mass convention for both [atoms] and [atomtypes].
    for a in atoms:
        a[7]=format(tool['masses'][a[1]],'.6f')
    for t,_ in at:
        t[2]=format(tool['masses'][t[0]],'.6f')
    result=(order,types,atoms,at,adjusted,logs,comparisons,centers,summary,tests)
    return result,(top.signature(p,atoms,at,adjusted),signature)


def build(job,previous,out,home=None,sobtop=None,mode='aromatic',static=False,gmx=None):
    poses,proof,prior=ambercheck.source(job,previous)
    require(mode in ('aromatic','library','both'),'Select a supported nitrogen policy')
    ref=proof['reference']
    require(all(x.resolve() not in (out.resolve(),*out.resolve().parents) for x in (job.parent,previous)),
            'Use a fresh tree outside the input folders')
    out.mkdir(parents=True)
    with scratch('tables230_') as tables:
        tool=ff.install(home,sobtop,tables)
        shutil.copyfile(tables/'forcefield.json',out/'forcefield.json')
        doc=dict(schema=SCHEMA,reference=ref,profile=ff.VERSION,p22_sha256=prior,job_sha256=proof['job_sha256'],
                 policy=mode,charges='WAITING_RESP2',status='REVIEW_PARAMETERS',simulation_ready=False,mdrun=False,
                 members={})
        summaries,mapping,comparisons,centers,sites_all,trials=[],[],[],[],[],[]
        for name in [ref]+[m for m in poses if m!=ref]:
            p=poses[name]
            folder=out/name
            src=previous/name
            folder.mkdir()
            local=local_sites(poses[ref],p)
            if local:
                table(folder/'local-stereo.csv',local)
            for filename in ('lig.mol2','conversion.json'):
                shutil.copyfile(src/filename,folder/filename)
            bonds={(a,b):v for a,b,v in read(folder/'conversion.json')['bond_orders']}
            typed,version=gaff.sobtop(tool['sob'],folder,p['xyz'],p['names'],bonds)
            ff.type_molecule(tool,folder,p,bonds,typed)
            result,sig=chemistry(folder,p,src,tool,mode)
            order,types,atoms,at,entries,logs,comparison_rows,impropers,review,tests=result
            if name==ref:
                baseline=sig
            require(sig==baseline,'Members differ after mapping to the reference, inspect raw results')
            rows=atom_rows(p,folder,order,types,src,poses[ref])
            table(folder/'atom-map.csv',rows)
            mapping.extend(rows)
            comparisons.extend(comparison_rows)
            centers.extend(impropers)
            sites_all.extend(review)
            trials.extend(tests)
            draft(folder,p,atoms,at,entries,mode)
            record=dict(cip=labels(p['mol']),pose_id=p['pose_id'],atoms=len(rows),
                        hydrogens=sum(r['element']=='H' for r in rows),type_changes=sum(r['gaff2_type']!=r['old_type'] for r in rows),
                        sobtop_version=version,reference_match=True,leap=logs,
                        counts={k:len(v) for k,v in entries.items()},tag_roundtrip=ligands.roundtrip(rows))
            if static:
                record['static']=ligands.static_check(folder,binary(gmx,['gmx','gmx_mpi']),p,types,entries)
                record['readback']=lt.check_dump(folder/'static-check/readback.log',entries,atoms)
            doc['members'][name]=record
            summaries.append(dict(molecule=name,atoms=len(rows),hydrogens=record['hydrogens'],cip=str(record['cip']),
                type_changes=record['type_changes'],policy=mode,
                **{k:v['impropers'] for k,v in logs.items()},
                selected_count=len(entries['impropers']),review=' '.join(r['center'] for r in review if r['action']!='GAFF230_LIBRARY'),
                static_check=static,simulation_ready=False))
            print(name,record['counts'],mode,flush=True)
        require(all(sha(Path(e['path']))==e['sha256'] for e in tool['proof']['files'].values()),
                'Amber installation changed')
        for stem,data in [('summary',summaries),('atom-map',mapping),('sobtop-vs-amber',comparisons),
                          ('improper-centers',centers),('sites',sites_all),('order-sensitivity',trials)]:
            if data:
                table(out/(stem+'.csv'),data)
        doc['files']=ligands.hashes(out)
        save(out/'manifest.json',doc)
        save(out/'manifest.sha256',sha(out/'manifest.json')+'\n')
    return verify(job,previous,out)


def verify(job,previous,out,home=None):
    poses,proof,prior=ambercheck.source(job,previous)
    doc=read(out/'manifest.json')
    require(doc['schema']==SCHEMA and sha(out/'manifest.json')==(out/'manifest.sha256').read_text().strip()
            and doc['job_sha256']==proof['job_sha256'] and doc['p22_sha256']==prior and
            doc['files']==ligands.hashes(out) and set(doc['members'])==set(poses) and
            doc['reference']==proof['reference'] and doc['profile']==ff.VERSION and not doc['simulation_ready']
            and not doc['mdrun'] and doc['charges']=='WAITING_RESP2','Changed job, audit or outputs')
    # Rebuild the draft from archived Amber files. No new execution of external programs.
    with scratch('verify230_') as wd:
        # The primary GAFF file is required for a physics-level audit.
        home=home or Path(read(out/'forcefield.json')['home'])
        dat=home/'dat/leap/parm/gaff2.dat'
        lib,masses,_=ff.materialize(dat,wd)
        flags=ff.flags(home)
        rows=[]
        ref=proof['reference']
        for name in [ref]+[m for m in poses if m!=ref]:
            folder=out/name
            p=poses[name]
            local_sites(poses[ref],p)
            ambercheck.verify_probes(out,p)
            result,sig=chemistry(folder,p,previous/name,dict(lib=lib,masses=masses,flags=flags),doc['policy'],True)
            order,types,atoms,at,entries,logs,_,_,sites_read,_=result
            if name==ref:
                baseline=sig
            require(sig==baseline and doc['members'][name]['leap']==logs,'Different topology evidence')
            rows.extend(atom_rows(p,folder,order,types,previous/name,poses[ref]))
            if 'static' in doc['members'][name]:
                evidence=lt.check_dump(folder/'static-check/readback.log',entries,atoms)
                require(evidence==doc['members'][name]['readback'],'Wrong GROMACS evidence')
            trial=wd/name
            trial.mkdir()
            draft(trial,p,atoms,at,entries,doc['policy'])
            require(all(sha(f)==sha(folder/f.name) for f in trial.iterdir()),'Rebuilt draft differs')
        table(wd/'atom-map.csv',rows)
        require(sha(wd/'atom-map.csv')==sha(out/'atom-map.csv'),'Changed atom map')
    print('Verified',len(rows),'atoms. REVIEW_PARAMETERS WAITING_RESP2. No MD.')
    return doc


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    modes=parser.add_subparsers(dest='action',required=True)
    for sub in ('build','verify'):
        cmd=modes.add_parser(sub)
        cmd.add_argument('--job',type=Path,required=True)
        cmd.add_argument('--from',dest='previous',type=Path,required=True)
        if sub=='build':
            cmd.add_argument('--out',type=Path,required=True)
            cmd.add_argument('--amber-home',type=Path)
            cmd.add_argument('--sobtop-dir',type=Path)
            cmd.add_argument('--nitrogen',choices=['library','aromatic','both'],default='aromatic')
            cmd.add_argument('--static-check',action='store_true')
            cmd.add_argument('--gmx')
        else:
            cmd.add_argument('--check',type=Path,required=True)
            cmd.add_argument('--amber-home',type=Path)
    a=parser.parse_args()
    try:
        if a.action=='verify':
            verify(a.job,a.previous,a.check,a.amber_home)
        else:
            build(a.job,a.previous,a.out,a.amber_home,a.sobtop_dir,a.nitrogen,a.static_check,a.gmx)
    except (Review,OSError,ValueError,KeyError,IndexError,subprocess.SubprocessError) as exc:
        sys.exit('P2.2.2 stopped: '+str(exc))

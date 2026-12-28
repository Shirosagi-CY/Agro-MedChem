"""P2.1/2.2: confirmed all-H poses to audited, non-production Sobtop ligand drafts."""
import argparse
from collections import Counter
from pathlib import Path
import sys
import re
import shutil
import subprocess
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'p152'))
from mw import save,sha,read,table,require,scratch
from gaussian_io import binary
from stereo_map import labels
from gaff import installation,sobtop
from poses import load_poses,local_sites,mol2,crosswalk,csvrows,validate_xyz
from topology import read_raw,audit,signature,write_draft,gro,coverage


def cli():
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest='action',required=True)
    for name in ('map','build','verify'):
        p=sub.add_parser(name)
        p.add_argument('--job',type=Path,required=True,help='P1.5.1 qm folder')
        if name=='verify':
            p.add_argument('--from',dest='previous',type=Path,required=True)
        else:
            p.add_argument('--out',type=Path,required=True)
            p.add_argument('--obabel')
        if name=='build':
            p.add_argument('--sobtop-dir',type=Path)
            p.add_argument('--profile',choices=['active','bundled'],default='active')
            p.add_argument('--static-check',action='store_true',help='Check scratch copy via grompp and dump only')
            p.add_argument('--gmx')
    return parser


def member_values(rows,reference,member):
    """Use member values only once, and cross-check against the R/reference vector.
    Input keys are one-based. Called with nonphysical row tags in P2.1/2.2."""
    ids=set(range(1,len(rows)+1))
    require(set(member)==set(reference)==ids and {r['reference_row'] for r in rows}==ids
            and {r['member_row'] for r in rows}==ids and {r['itp_row'] for r in rows}==ids,
            'Non-bijective mapping')
    result={}
    for row in rows:
        value=member[row['member_row']]
        require(value==reference[row['reference_row']],'Member payload was misaligned or mapped twice')
        result[row['itp_row']]=value
    return [result[i] for i in sorted(ids)]


def roundtrip(rows):
    tags={i:'REF_'+str(i) for i in range(1,len(rows)+1)}
    member={r['member_row']:tags[r['reference_row']] for r in rows}
    itp=member_values(rows,tags,member)
    require({r['reference_row']:itp[r['itp_row']-1] for r in rows}==tags,'ID round trip failed')
    return len(itp)


def check_compiled(text,pose,entries):
    """Check TPR interaction records. grompp can remove zero-amplitude proper terms."""
    end={}
    for key,sec in [('BONDS','bonds'),('ANGLES','angles'),('PDIHS','propers'),
                    ('PIDIHS','impropers'),('LJ14','pairs'),('POSRES','restraints')]:
        matches=re.findall(r'(?m)^\s*\d+\s+type=\s*\d+ \('+key+r'\)[ \t]*([0-9 \t]+)$',text)
        actual=Counter(tuple(int(i)+1 for i in v.split()) for v in matches)
        if key=='POSRES':
            expected=Counter((r['member_row'],) for r in pose['rows'] if r['element']!='H')
        else:
            expected=Counter(ids for ids,params,_ in entries[sec])
        if key=='PDIHS' and expected!=actual:
            nonzero=Counter(ids for ids,params,_ in entries[sec] if float(params[2])!=0)
            require(actual==nonzero,'Nonzero proper torsions lost or reordered in TPR')
            end['pruned_zero_propers']=sum(expected.values())-sum(actual.values())
        else:
            require(expected==actual,'Changed interaction IDs in compiled '+key)
        end[sec]=sum(actual.values())
    return end


def static_check(folder,gmx,pose,types,entries):
    """Do not run mdrun. The temporary preprocessor input is never exposed as a job."""
    diag=folder/'static-check'
    diag.mkdir()
    with scratch('gmx_p2_') as wd:
        for file in ('ligand.top','ligand.itp','posre_lig.itp','ligand_types.itp'):
            shutil.copyfile(folder/file,wd/file)
        # A scratch box makes a ligand-only topology acceptable to the preprocessor.
        lines=(folder/'ligand.gro').read_text(encoding='utf8').splitlines()
        edge=max(12.,float(np.ptp(pose['xyz'],axis=0).max()/10+4))
        save(wd/'check.gro','\n'.join(lines[:-1])+'\n'+(' %12.6f'%edge)*3+'\n')
        save(wd/'check.mdp','integrator = md\nnsteps = 0\ngen-vel = no\ncontinuation = yes\n'
             'define = -DAGRO_STATIC_CHECK -DPOSRES_LIG\ncutoff-scheme = Verlet\n'
             'pbc = xyz\nrcoulomb = 1.0\nrvdw = 1.0\nconstraints = none\n')
        shutil.copyfile(wd/'check.mdp',diag/'check.mdp')
        runs=[]
        for cmd,log in [(['grompp','-f','check.mdp','-p','ligand.top','-c','check.gro',
                           '-r','check.gro','-pp','processed.top','-o','check.tpr'],'preprocess.log'),
                        (['dump','-s','check.tpr'],'readback.log')]:
            runs.append([str(gmx)]+cmd)
            run=subprocess.run(runs[-1],cwd=wd,stdin=subprocess.DEVNULL,stdout=subprocess.PIPE,
                               stderr=subprocess.PIPE,timeout=90)
            text=(run.stdout+b'\n'+run.stderr).decode(errors='replace').replace('\r','')
            save(diag/log,text)
            require(run.returncode==0 and not re.search(r'(?im)^\s*WARNING\b',text),
                    'Static validation failed, inspect '+str(diag/log))
        def parse(pattern):
            pairs=re.findall(pattern,text,re.M)
            require([int(i) for i,v in pairs]==list(range(len(types))),'Missing or reordered GROMACS atom records')
            return [v for i,v in pairs]
        names=parse(r'^\s*atom\[\s*(\d+)\]=\{name="([^"]+)"')
        check=parse(r'^\s*type\[\s*(\d+)\]=\{name="([^"]+)"')
        xyz=np.array([v.split(',') for v in parse(r'^\s*x\[\s*(\d+)\]=\{([^}]+)\}')],float)*10
        charges=np.array(parse(r'^\s*atom\[\s*(\d+)\]=\{type=.*?\bq=\s*([^,]+),'),float)
        require(check==types and names==pose['names'] and np.count_nonzero(charges)==0 and
                np.allclose(xyz,pose['xyz'],rtol=6.e-6,atol=1.e-5),'TPR static atom check failed')
        validate_xyz(pose['mol'],xyz)
        summary=dict(status='STATIC_ONLY',commands=runs,temporary_box_nm=edge,atoms=len(types),
                     compiled=check_compiled(text,pose,entries),
                     max_dump_component_error_A=float(np.max(abs(xyz-pose['xyz']))),
                     charges='zero placeholders only',steps_executed=0,mdrun=False,
                     expanded_top_sha256=sha(wd/'processed.top'),gmx_sha256=sha(gmx))
        save(diag/'check.json',summary)
    return summary


def hashes(out):
    return {p.relative_to(out).as_posix():sha(p) for p in sorted(out.rglob('*')) if p.is_file()
            and p.relative_to(out).as_posix() not in ('manifest.json','manifest.sha256')}


def verify(folder,report,poses):
    require(sha(folder/'manifest.json')==(folder/'manifest.sha256').read_text().strip(),'Manifest changed')
    doc=read(folder/'manifest.json')
    require(doc['schema']=='agro-p2-ligands-1' and doc['job_sha256']==report['job_sha256']
            and doc['files']==hashes(folder) and set(doc['members'])==set(poses),'Changed files or input job')
    for name,p in poses.items():
        dest=folder/name
        rows=csvrows(dest/'atom-map.csv')
        require(len(rows)==len(p['rows']) and all(r['resp2_e']=='' and
                all(r[k]==str(v) for k,v in original.items()) for r,original in zip(rows,p['rows'])),
                'Changed atom labels, parents or charge provenance')
        if doc['action']=='build':
            labels_out,xyz=gro(dest/'ligand.gro',8)
            require(labels_out==p['names'] and np.max(abs(xyz-p['xyz']))<5.01e-8,'Wrong GRO')
            validate_xyz(p['mol'],xyz)
            types=[r['gaff2_type'] for r in rows]
            order,_,atoms,at,entries=read_raw(dest,p,types)
            coverage(p,entries)
            require(all(int(rows[j-1]['sobtop_row'])==i and int(rows[j-1]['itp_row'])==j
                        for i,j in enumerate(order,1)),'Wrong native or ITP map')
            with scratch('p2_verify_') as rebuilt:
                write_draft(rebuilt,p,atoms,at,entries)
                for f in rebuilt.iterdir():
                    require(sha(f)==sha(dest/f.name),'Changed draft or mapping in '+f.name)
        print('Verified',name,len(rows),'rows',doc['members'][name]['status'])
    return doc


def execute(args):
    poses,proof=load_poses(args.job)
    if args.action=='verify':
        return verify(args.previous,proof,poses)
    exe=binary(args.obabel,['obabel'])
    build=args.action=='build'
    if build:
        install=installation(args.sobtop_dir,args.profile)
        gmx=binary(args.gmx,['gmx','gmx_mpi']) if args.static_check else None
    out=args.out
    out.mkdir(parents=True)
    reference=proof['reference']
    doc=dict(schema='agro-p2-ligands-1',action=args.action,job_sha256=proof['job_sha256'],
             reference=reference,members={},charges='WAITING_RESP2',simulation_ready=False,
             obabel=str(exe),obabel_sha256=sha(exe),sources=proof['members'])
    if build:
        save(out/'forcefield.json',install[2])
        doc['forcefield']=install[2]['profile']
    summary=[]
    issues=[]
    baseline=None
    for name,p in poses.items():
        folder=out/name
        folder.mkdir()
        require(not any((folder/k).exists() for k in ['lig.mol2','ligand.itp']),'Unexpected output collision')
        sites=local_sites(poses[reference],p)
        if sites:
            table(folder/'local-stereo.csv',sites)
        bonds=mol2(p,exe,folder)
        rows=p['rows']
        record=dict(pose_id=p['pose_id'],cip=labels(p['mol']),net_charge=p['charge'],atoms=len(rows),
                    hydrogens=sum(r['element']=='H' for r in rows),mirror=p['mirror'],
                    graph_counts={key:len(v) for key,v in p['graph'].items()},status='MAPPED')
        if build:
            types,version=sobtop(install,folder,p['xyz'],p['names'],bonds)
            order,err,atoms,at,entries=read_raw(folder,p,types)
            audit_rows,review,series=audit(p,types,atoms,at,entries,install[1])
            table(folder/'parameter-audit.csv',audit_rows)
            issues.extend([dict(molecule=name,**r) for r in review])
            sig=signature(p,atoms,at,entries)
            if name==reference:
                baseline=sig
            if sig!=baseline:
                save(folder/'parameter-differences.json',dict(
                    reference_only=[str(t) for t in (baseline-sig).elements()],
                    member_only=[str(t) for t in (sig-baseline).elements()]))
                issues.append(dict(molecule=name,section='CROSSCHECK',atoms='',types='',status='DIFFERENT',
                              source_key='',library_lines='',gromacs_values='',note='See parameter-differences.json'))
            for native,j in enumerate(order,1):
                rows[j-1].update(sobtop_row=native,itp_row=j,gro_row=j,gaff2_type=types[j-1])
            normalized=write_draft(folder,p,atoms,at,entries)
            record.update(status='REVIEW_PARAMETERS' if review or sig!=baseline else 'WAITING_RESP2',
                     sobtop_version=version,atom_types=len(at),atom_id_roundtrip=roundtrip(rows),
                     sobtop_max_component_error_A=err,gro_max_component_error_A=normalized,
                     raw_counts={k:len(v) for k,v in entries.items()},alternative_series=series,
                     parameter_checks=len(audit_rows),mapped_parameters_equal=sig==baseline,
                     fallback=sum(r['status']=='SOBTOP_FALLBACK' for r in review),
                     review_count=len(review)+int(sig!=baseline))
            if gmx:
                record['static_check']=static_check(folder,gmx,p,types,entries)
        table(folder/'atom-map.csv',rows)
        doc['members'][name]=record
        summary.append(dict(molecule=name,pose_id=p['pose_id'],cip=str(record['cip']),atoms=len(rows),
                   hydrogens=record['hydrogens'],charge_status='WAITING_RESP2',status=record['status'],
                   review_count=record.get('review_count',''),simulation_ready=False))
        print(name,record['cip'],record['status'],'WAITING_RESP2',flush=True)
    table(out/'summary.csv',summary)
    table(out/'crosswalk.csv',crosswalk(poses,reference))
    if issues:
        table(out/'review.csv',issues)
    doc['files']=hashes(out)
    save(out/'manifest.json',doc)
    save(out/'manifest.sha256',sha(out/'manifest.json')+'\n')
    return verify(out,proof,load_poses(args.job)[0])


if __name__=='__main__':
    try:
        execute(cli().parse_args())
    except Exception as exc:
        sys.exit('REVIEW: '+str(exc))

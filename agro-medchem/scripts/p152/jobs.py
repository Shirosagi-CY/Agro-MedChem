"""Preflight, input provenance and serial Gaussian runner. No Gaussian call during import."""
from pathlib import Path
import csv
import os
import re
import shutil
import subprocess
import tempfile
import numpy as np
from mw import require, read, save, sha, sites, table
from main import load_job
from chemistry import read_gjf
from stereo_map import priority, coordinates, signed, from_coordinates, match, permutation
from gaussian_read import inspect_files, compare, check_phase, read_fchk, read_log
from gaussian_io import ROUTES, run_job, resources, binary

WAVE=('.fch','.fchk')
LOG=('.out','.log')


def route_key(text):
    return re.sub(r'\s+','',text).lower().replace('empiricaldispersion=','em=')


def stage_input(file,phase):
    text=file.read_text(encoding='utf-8-sig')
    parts=re.split(r'\n[ \t]*\n',text.strip())
    lines=parts[0].splitlines()
    route=' '.join(l.strip() for l in lines if not l.startswith('%'))
    require(route.startswith('#') and '--link1--' not in text.lower(),'Expected single Gaussian route')
    check_phase(route,phase)
    settings={}
    for line in lines:
        if line.startswith('%'):
            k,_,v=line[1:].partition('=')
            k=k.lower().strip()
            require(k not in settings and k in ('mem','nprocshared','oldchk','chk'),'Unexpected Link 0 setting '+k)
            settings[k]=v.strip()
    require(settings.get('chk')==phase+'.chk' and settings.get('oldchk')==
            (None if phase=='opt' else 'opt.chk'),'Keep the original independent checkpoint names')
    key=route_key(route)
    if phase=='opt':
        require(re.search(r'\bfreq\b',route,re.I) and len(parts)==3,'Use opt freq, one title and coordinates')
    else:
        require('geom=allcheck' in key and len(parts)==1,'Single points require geom=allcheck and no coordinates')
        if phase=='water':
            require('smd' in key,'Water single point must use SMD')
    mem=re.fullmatch(r'(\d+)(GB|MB)',settings.get('mem',''),re.I)
    threads=int(settings.get('nprocshared','0'))
    require(mem and int(mem[1])>0 and threads>0,'Invalid %mem or %nprocshared')
    return dict(sha256=sha(file),route=route,mem_GiB=int(mem[1])/(1024 if mem[2].upper()=='MB' else 1),
                cores=threads)


def atom_rows(job,mols):
    ref=mols[0]
    rows=[]
    require(job['reference']==job['members'][0]['name'] and priority(ref)==min(map(priority,mols)),
            'Representative is not the structure-preferred member')
    for k,(member,mol) in enumerate(zip(job['members'],mols)):
        perm=permutation(member['mapping'])
        mirror=member['mapping']['mirror']
        require(len(perm)==ref.GetNumAtoms()==mol.GetNumAtoms() and
                (k or (not mirror and list(perm)==list(range(len(perm))))),'Reference order mismatch')
        for i,t in enumerate(perm.tolist()):
            a,b=ref.GetAtomWithIdx(i),mol.GetAtomWithIdx(t)
            near=[v.GetIdx() for v in a.GetNeighbors()]
            after=[int(perm[v]) for v in near]
            require((a.GetAtomicNum(),a.GetFormalCharge())==(b.GetAtomicNum(),b.GetFormalCharge())
                    and sorted(after)==sorted(v.GetIdx() for v in b.GetNeighbors()) and
                    all(ref.GetBondBetweenAtoms(i,j).GetBondType()==mol.GetBondBetweenAtoms(t,v).GetBondType()
                        for j,v in zip(near,after)),'Member connectivity changed')
            if len(near)==4:
                v1,v2=signed(coordinates(ref)[near]),signed(coordinates(mol)[after])
                require(abs(v1)>.01 and abs(v2)>.01 and (v1*v2<0)==mirror,
                        f'Local handedness mismatch at reference row {i+1}')
            h=a.GetAtomicNum()==1
            rows.append(dict(molecule=member['name'],member_row=t+1,reference_row=i+1,
                 element=a.GetSymbol(),parent_row=after[0]+1 if h else '',reference_parent=near[0]+1 if h else ''))
    return sorted(rows,key=lambda r:(r['molecule'],r['member_row']))


def preflight(folder):
    job,mols=load_job(folder)
    rows=atom_rows(job,mols)
    selection={}
    if job.get('origin')=='confirmed_pose':
        root=folder.parent
        require(sha(root/'audit.json')==(root/'audit.sha256').read_text().strip(),'Modified parent audit')
        audit=read(root/'audit.json')
        for key,h in audit['files'].items():
            if not key.endswith('.gjf'):
                require(sha(root/key)==h,'Changed parent file '+key)
        handoff=read(root/'provenance'/'handoff.json')
        require(handoff.get('confirmed') is True,'Unconfirmed pose selection')
        selection={r['pose_id']:r['engine'] for r in handoff['md']}
        with (folder/'atom_map.csv').open(encoding='utf-8-sig') as f:
            parent=sorted(csv.DictReader(f),key=lambda r:(r['molecule'],int(r['member_row'])))
        require(len(parent)==len(rows) and all(all(str(v)==r[key] for key,v in a.items())
            for a,r in zip(rows,parent)),'Pose/charge row map disagrees with member templates')
        for member,record in zip(job['members'],audit['members']):
            require(member['pose_id']==record['pose_id'] and member['pose_id'] in selection
                    and member['sha256']==sha(root/record['md_folder']/'pose.sdf'),
                    'MD pose no longer matches the calculation job')
    gjf={p:stage_input(folder/(p+'.gjf'),p) for p in ROUTES}
    for p,rec in gjf.items():
        rec['edited']=rec['sha256']!=job['initial_gjf_sha256'][p]
    opt=(folder/'opt.gjf').read_text(encoding='utf-8-sig')
    ref=mols[0]
    qmult=re.split(r'\n[ \t]*\n',opt.strip())[2].splitlines()[0]
    require(list(map(int,qmult.split()))==[job['charge'],job['multiplicity']],'Changed electronic state')
    seed=read_gjf(opt,[])
    require([a.GetAtomicNum() for a in seed.GetAtoms()]==[a.GetAtomicNum() for a in ref.GetAtoms()]
            and np.allclose(coordinates(seed),coordinates(ref),atol=1e-6,rtol=0),'Changed Gaussian seed/order')
    nongas=re.sub(r'scrf\s*=\s*\([^)]*\)','',gjf['water']['route'],flags=re.I)
    require(route_key(nongas)==route_key(gjf['gas']['route']),'Check matching gas/water single-point settings')
    state=resources()
    report=dict(reference=job['reference'],job_sha256=sha(folder/'job.json'),resources=state,stages=gjf,
        members=[dict(name=r['name'],cip=r['cip'],pose=r.get('pose_id'),sha256=r['sha256'],
                      source_engine=selection.get(r.get('pose_id'))) for r in job['members']],
        atom_count=ref.GetNumAtoms(),hydrogens=sum(a.GetAtomicNum()==1 for a in ref.GetAtoms()),sites=sites(ref),
        memory_warning=any(p['mem_GiB']>state['free_at_generation_GiB'] for p in gjf.values()))
    return job,mols,rows,report


def start_proof(path,ref,final):
    text=path.read_text(errors='replace')
    first=re.search(r'(?m)^\s*(?:Standard|Input|Z-Matrix) orientation:\s*$',text)
    if not first:
        return None
    cols=[]
    for line in text[first.end():].splitlines():
        t=line.split()
        if len(t)==6 and t[0].isdigit():
            require(int(t[0])==len(cols)+1,'Invalid starting center IDs')
            cols.append(t)
        elif cols:
            break
    require(len(cols)==ref.GetNumAtoms(),'Incomplete starting geometry')
    z=[int(r[1]) for r in cols]
    xyz=np.array([r[3:] for r in cols],float)
    initial=match(ref,from_coordinates(z,xyz),external=True)
    p=permutation(initial)
    require(z==final['z'],'Atom sequence changed within optimization')
    # CH3 rotation may permute equivalent protons, but never accept CH2 swaps.
    end=permutation(final['atom_check'])
    flexible=[np.array(g['hydrogens'])-1 for g in sites(ref) if len(g['hydrogens'])==3]
    for i in np.nonzero(p!=end)[0]:
        require(any(i in g and set(p[g])==set(end[g]) for g in flexible),
                'Optimization center tracking ambiguous at reference row '+str(i+1))
    delta=compare(coordinates(ref),xyz[p])
    return dict(max_initial_delta_A=delta,initial_rows=initial['row_map'],terminal_rows=final['atom_check']['row_map'])


def verify(job,ref,files,report):
    for phase,paths in files.items():
        require(sum(p.suffix.lower() in LOG for p in paths)<=1 and
                sum(p.suffix.lower() in WAVE for p in paths)<=1,'Select only one log and one wave per stage')
    trace_evidence=None
    try:
        data,sources=inspect_files(job,ref,files)
    except ValueError as exc:
        logs=[p for p in files.get('opt',[]) if p.suffix.lower() in LOG]
        if not str(exc).startswith('Large conformer difference (') or len(logs)!=1:
            raise
        from optimization_track import trace
        relaxed,trace_evidence=trace(logs[0],ref)
        data,sources=inspect_files(job,relaxed,files)
    proof=None
    logs=set()
    for phase,records in data.items():
        route=report['stages'][phase]['route']
        for rec in records:
            file=Path(rec['file'])
            rec['sha256']=sha(file)
            if rec['route']:
                require(route_key(route)==route_key(rec['route']),phase+' route differs from job GJF')
            if rec['wave']:
                continue
            logs.add(phase)
            if phase=='opt':
                n=ref.GetNumAtoms()
                linear=np.linalg.matrix_rank(coordinates(ref)-coordinates(ref).mean(axis=0),tol=1e-4)<2
                require(len(rec['frequencies'])==3*n-(5 if linear else 6),'Incomplete optimization frequency set')
                proof=start_proof(file,ref,rec)
                if trace_evidence is not None:
                    proof['center_history']=trace_evidence
    missing=sorted({'gas','water'}-set(sources))
    summary=dict(reference=job['reference'],files=data,usable_wavefunctions=list(sources),
                 missing_for_resp2=missing,optimization=proof,missing_logs=sorted(set(ROUTES)-logs),
                 verified_for_delivery=bool(proof and not missing and set(ROUTES)==logs))
    return summary,sources


def collect(args):
    files={k:list(getattr(args,k) or []) for k in ROUTES}
    if args.results:
        require(not any(files.values()),'Choose --results or explicit phase files')
        for p in sorted(args.results.iterdir()):
            ext=p.suffix.lower()
            if not p.is_file() or ext not in LOG+WAVE:
                continue
            if p.stem.lower() in files:
                phase=p.stem.lower()
            else:
                route=(read_fchk(p) if ext in WAVE else read_log(p))['route']
                require(route,'Select explicit stage for '+str(p))
                phase='opt' if re.search(r'\bopt\b',route,re.I) else ('water' if 'scrf' in route.lower() else 'gas')
            files[phase].append(p)
    return files


def snapshot(files,out):
    out.mkdir()
    result={k:[] for k in ROUTES}
    manifest=[]
    for phase,paths in files.items():
        for path in paths:
            ext=path.suffix.lower()
            require(ext in WAVE+LOG,'Supply .fch/.fchk or .log/.out')
            dest=out/(phase+ext)
            require(not dest.exists(),'More than one candidate for '+phase)
            shutil.copyfile(path,dest)
            require(sha(dest)==sha(path),'Source changed during import')
            manifest.append(dict(original=str(path.resolve()),copy=dest.name,sha256=sha(dest)))
            result[phase].append(dest)
    save(out/'origin.json',manifest)
    return result


def format_only(args):
    require(args.chk.suffix.lower()=='.chk','Expected an existing Gaussian .chk')
    exe=binary(args.formchk,['formchk'])
    with tempfile.TemporaryDirectory(prefix='fchk_') as td:
        wd=Path(td)
        shutil.copyfile(args.chk,wd/'input.chk')
        with (args.out/'format.txt').open('xb') as log:
            r=subprocess.run([str(exe),'input.chk','result.fchk'],cwd=wd,stdin=subprocess.DEVNULL,
                             stdout=log,stderr=subprocess.STDOUT,timeout=3600)
        require(not r.returncode,'formchk failed, see format.txt')
        data=read_fchk(wd/'result.fchk')
        dest=args.out/(args.chk.stem+'.fchk')
        shutil.copyfile(wd/'result.fchk',dest)
        save(args.out/'conversion.json',dict(input=str(args.chk),sha256=sha(args.chk),
             executable=str(exe),output_sha256=sha(dest),route=data['route']))


def local(args,job,ref,report):
    """Separate immutable attempts. Reuse only matching, verified parents and results."""
    require(args.execute,'Only run --execute may start Gaussian')
    root=args.out/'gaussian'
    root.mkdir(exist_ok=True)
    phases=['opt']+(['gas','water'] if args.stage=='all' else ([args.stage] if args.stage!='opt' else []))
    files={}
    parent=None
    for key in phases:
        spec=report['stages'][key]
        identity=dict(job_sha256=report['job_sha256'],gjf=spec['sha256'],parent=sha(parent) if parent else None)
        attempt=None
        for p in sorted(root.glob(key+'-*/complete.json'),reverse=True):
            meta=read(p)
            if meta['identity']==identity:
                require(all(sha(p.parent/f)==v for f,v in meta['files'].items()),'Changed cached Gaussian files')
                attempt=p.parent
                print('Reusing',key,attempt)
                break
        if not attempt:
            state=resources()
            require(args.allow_low_memory or spec['mem_GiB']<=state['free_at_generation_GiB'],
                    'Available memory below requested %mem, adjust GJF or wait')
            attempt=Path(tempfile.mkdtemp(prefix=key+'-',dir=str(root.resolve())))
            gjf=key+'.gjf'
            shutil.copyfile(args.job/gjf,attempt/gjf)
            require(sha(attempt/gjf)==spec['sha256'],'Input changed during scheduling')
            disk=shutil.disk_usage(args.scratch or tempfile.gettempdir()).free
            exe=binary(args.gaussian or os.getenv('GAUSSIAN_EXE'),['g16','g09'])
            save(attempt/'start.json',dict(identity=identity,resources=state,free_scratch_bytes=disk,exe=str(exe)))
            with tempfile.TemporaryDirectory(prefix='qm152_',dir=args.scratch) as td:
                tmp=Path(td)
                shutil.copyfile(attempt/gjf,tmp/gjf)
                if parent:
                    shutil.copyfile(parent,tmp/'opt.chk')
                    require(sha(tmp/'opt.chk')==identity['parent'],'Parent checkpoint changed')
                try:
                    run_job(tmp,key,str(exe),args.formchk)
                finally:
                    for end in ['.log','.console.txt','.chk','.fchk']:
                        f=tmp/(key+end)
                        if f.is_file():
                            shutil.copyfile(f,attempt/f.name)
        files[key]=[attempt/(key+ext) for ext in ('.log','.fchk')]
        inspection,_=verify(job,ref,files,report)
        require(inspection['optimization'],'Unverified Gaussian seed')
        if key=='opt':
            parent=attempt/'opt.chk'
        if not (attempt/'complete.json').exists():
            save(attempt/'complete.json',dict(identity=identity,files={f.name:sha(f) for f in
                 files[key]+[attempt/(key+'.chk'),attempt/(key+'.gjf')]}))
    return files

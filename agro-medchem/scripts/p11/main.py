"""P1.1. Identify mirror partners, prepare Gaussian jobs and map RESP2 charges."""
import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path
from collections import defaultdict
import shutil

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from rdkit import Chem
from chemistry import Review, signature, check_geometry
from stereo_map import stereo, labels, priority, pair_key, match, permutation, coordinates
from gaussian_io import ROUTES, gjf, resources, run_job


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path, obj):
    with path.open("x", encoding="utf8", newline="\n") as f:
        if isinstance(obj, str):
            f.write(obj)
        else:
            json.dump(obj, f, ensure_ascii=False, allow_nan=False, indent=2)


def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def table(path, rows):
    with path.open("x", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def template(path):
    mol = Chem.MolFromMolBlock(path.read_text(encoding="utf-8-sig"), removeHs=False)
    if not mol or Chem.AddHs(mol).GetNumAtoms()!=mol.GetNumAtoms() or len(Chem.GetMolFrags(mol))!=1:
        raise Review("A connected full-H SDF is required")
    if any(a.GetNumRadicalElectrons() or a.GetIsotope() for a in mol.GetAtoms()):
        raise Review("Open shells or isotopes need a separate protocol")
    check_geometry(mol)
    return stereo(mol)


def load_record(root, path):
    d = read(path)
    if d['status'] != 'PASS':
        raise Review("P0 status " + d['status'])
    file = next((k for k in d['files'] if k.endswith('.sdf')),None)
    if not file:
        raise Review("P0 must export an all-H SDF")
    src = (root / file).resolve()
    if root.resolve() not in src.parents or sha(src)!=d["hashes"][file]:
        raise Review("Changed P0 file or inconsistent path")
    mol = template(src)
    if signature(mol)!=d["smiles"] or len(d['atom_map'])!=mol.GetNumAtoms():
        raise Review("P0 identity check failed")
    for i, a in enumerate(mol.GetAtoms()):
        row = d['atom_map'][i]
        if row['output_row']!=i+1 or row['element']!=a.GetSymbol():
            raise Review("P0 atom map mismatch")
    return dict(name=d['name'],src=src,mol=mol,source=d['source'],atom_map=d['atom_map'])


def group_records(items):
    # Group only distinct mirror forms. Repeated measurements/conformers
    # on one side are not automatically pooled.
    groups = defaultdict(list)
    for item in items:
        groups[pair_key(item['mol'])].append(item)
    for keys, group in groups.items():
        if keys[0]==keys[1]:
            for item in group:
                yield [item]
            continue
        group.sort(key=lambda r:priority(r['mol']))
        if len(group)>1 and (len(group)!=2 or signature(group[0]['mol'])==signature(group[1]['mol'])):
            if len({signature(i['mol']) for i in group})>1:
                yield group
            else:
                for item in group:
                    yield [item]
        else:
            yield group


def build(folder, group, info, routes):
    if len(group)>2:
        raise Review("Multiple conformers for a mirror pair. Select one record per member with --only.")
    ref = group[0]['mol']
    maps = []
    rows = []
    for i,rec in enumerate(group):
        target = rec['mol']
        if i:
            mapping = match(ref, target, mirror=True)
        else:
            mapping = dict(mirror=False, row_map=list(range(1,ref.GetNumAtoms()+1)),
                           equivalent_charge_required=[])
        perm = permutation(mapping)
        member = dict(name=rec['name'], input=rec['source'], template=f"member-{i}.sdf",
                      sha256=sha(rec['src']), cip=labels(target),smiles=signature(target),mapping=mapping)
        maps.append(member)
        for k,j in enumerate(perm):
            a = ref.GetAtomWithIdx(k)
            b = target.GetAtomWithIdx(int(j))
            is_h = a.GetAtomicNum()==1
            pa = a.GetNeighbors()[0].GetIdx() if is_h else None
            pb = b.GetNeighbors()[0].GetIdx() if is_h else None
            if a.GetSymbol()!=b.GetSymbol() or (is_h and perm[pa]!=pb):
                raise Review("Hydrogen parent or element mismatch")
            rows.append(dict(reference=group[0]['name'],ref_row=k+1,element=a.GetSymbol(),
                             member=rec['name'],member_row=j+1,
                             original_row=rec['atom_map'][j]['source_row'],
                             ref_parent=pa+1 if is_h else '',member_parent=pb+1 if is_h else '',
                             ref_cip=labels(ref).get(str(k+1),''),member_cip=member['cip'].get(str(j+1),'')))
    inputs = gjf(ref,info,routes,folder.name)
    folder.mkdir()
    for i,rec in enumerate(group):
        shutil.copyfile(rec['src'],folder/maps[i]['template'])
    table(folder/'atom_map.csv',rows)
    for phase,text in inputs.items():
        save(folder/(phase+'.gjf'),text)
    job = dict(reference=group[0]['name'],charge=Chem.GetFormalCharge(ref),multiplicity=1,
               members=maps,resources=info,initial_routes=routes,
               initial_gjf_sha256={s:sha(folder/(s+'.gjf')) for s in routes})
    save(folder/'job.json',job)
    save(folder/'job.sha256',sha(folder/'job.json')+'\n')
    return job


def prepare(args):
    info = resources(args.mem,args.cores)
    routes = {p:getattr(args,p+'_route') or default for p,default in ROUTES.items()}
    print(json.dumps(info,ensure_ascii=False))
    out = args.out
    if out.exists() and any(out.iterdir()):
        raise Review("Use a new output directory")
    records = sorted((args.p0/'records').glob('*.json'))
    if not records:
        raise Review("P0 records not found")
    picked, issues, jobs = [], [], []
    for path in records:
        if args.only and path.stem not in args.only:
            continue
        try:
            picked.append(load_record(args.p0,path))
        except (ValueError,OSError,RuntimeError,KeyError) as e:
            issues.append(dict(record=path.name,reason=str(e)))
    if args.only and set(args.only)-{p.stem for p in records}:
        raise Review("Unknown member in --only")
    out.mkdir(parents=True,exist_ok=True)
    save(out/'.agro-medchem-run.json',dict(stage='P1.1'))
    for i,group in enumerate(group_records(picked),1):
        folder=out/f"pair-{i:04d}"
        try:
            job=build(folder,group,info,routes)
            jobs.append(dict(folder=folder.name,representative=job['reference'],
                             members=[v["name"] for v in job['members']]))
        except (ValueError,OSError,RuntimeError) as e:
            issues.append(dict(record=[r['name'] for r in group],reason=str(e)))
    result=dict(workflows=len(jobs),jobs=jobs,review=issues)
    save(out/'batch.json',result)
    print(json.dumps(result,ensure_ascii=False,indent=2))
    return int(bool(issues))


def load_job(folder):
    if sha(folder/'job.json')!=(folder/'job.sha256').read_text().strip():
        raise Review("Changed job manifest")
    job=read(folder/'job.json')
    if job.get('origin')=='confirmed_pose' and sha(folder/'atom_map.csv')!=job['map_sha256']:
        raise Review("Changed pose-to-charge mapping")
    templates=[]
    for member in job['members']:
        src=folder/member['template']
        if sha(src)!=member['sha256']:
            raise Review("Changed template")
        m=template(src)
        if labels(m)!=member['cip'] or signature(m)!=member['smiles']:
            raise Review("Template identity changed")
        templates.append(m)
    return job,templates


def gather(args):
    from gaussian_read import inspect_files
    job,mols=load_job(args.job)
    files={}
    for phase in ROUTES:
        entries=getattr(args,phase)
        if args.results and entries:
            raise Review("Use --results or explicit stage files, not both")
        if args.results:
            entries=[p for suffix in ('.log','.out','.fchk','.fch')
                     for p in [args.results/(phase+suffix)] if p.exists()]
        files[phase]=entries
    data,sources=inspect_files(job,mols[0],files)
    for records in data.values():
        for row in records:
            row['sha256']=sha(Path(row['file']))
    args.out.mkdir(parents=True,exist_ok=False)
    save(args.out/'.agro-medchem-run.json',dict(stage="P1.1"))
    summary=dict(reference=job['reference'],files=data,usable_wavefunctions=list(sources),
                 missing_for_resp2=sorted({'gas','water'}-set(sources)))
    save(args.out/'inspection.json',summary)
    print("Verified files",list(data), "usable wavefunctions",list(sources),
          "still needed for RESP2",summary['missing_for_resp2'])
    if args.action=='analyze':
        from multiwfn_io import analyze
        analyze(args,job,mols,sources,save,table)


def execute(args):
    import tempfile
    from gaussian_read import inspect_files
    from chemistry import read_gjf
    import numpy as np
    job,templates=load_job(args.job)
    opt=read_gjf((args.job/'opt.gjf').read_text(encoding='utf-8-sig'),[])
    ref=templates[0]
    if ([a.GetAtomicNum() for a in opt.GetAtoms()]!=[a.GetAtomicNum() for a in ref.GetAtoms()]
        or not np.allclose(coordinates(opt), coordinates(ref),rtol=0,atol=1e-5)):
        raise Review("Edited Gaussian geometry. Revalidate the all-atom template first.")
    args.out.mkdir(parents=True,exist_ok=False)
    save(args.out/'.agro-medchem-run.json',dict(stage="P1.1"))
    # Gaussian Windows builds may create RWF files in the working directory.
    # Use a private scratch directory and keep each completed stage independently.
    with tempfile.TemporaryDirectory(prefix='agro_qm_',dir=args.scratch) as td:
        temp=Path(td)
        files={}
        for p in ROUTES:
            for dest in [args.out,temp]:
                shutil.copyfile(args.job/(p+'.gjf'),dest/(p+'.gjf'))
            try:
                run_job(temp,p,args.gaussian,args.formchk)
            finally:
                for f in temp.glob(p+'.*'):
                    if f.suffix!='.gjf':
                        shutil.copyfile(f,args.out/f.name)
            files[p]=[args.out/(p+'.log'),args.out/(p+'.fchk')]
            inspect_files(job,ref,files)
            if p==args.through:
                break


def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest='action',required=True)
    prep=sub.add_parser('prepare',help="Pair P0 entries by structure, then write editable GJFs")
    prep.add_argument('--p0',type=Path,required=True)
    prep.add_argument('--only',nargs='+')
    prep.add_argument('--mem',type=int,help='GB')
    prep.add_argument('--cores',type=int)
    for phase in ROUTES:
        prep.add_argument('--'+phase+'-route')
    calc=sub.add_parser('run',help="Explicitly run Gaussian and formchk in sequence")
    calc.add_argument('--gaussian')
    calc.add_argument('--formchk')
    calc.add_argument('--scratch',type=Path)
    calc.add_argument('--through',choices=ROUTES,default='water')
    audit=sub.add_parser('inspect',help="Validate external Gaussian logs/FCHK and atom indices")
    fit=sub.add_parser('analyze',help="Validate, then run Multiwfn on wavefunctions")
    for parser in (audit,fit):
        parser.add_argument('--results',type=Path,help='Folder with opt/gas/water logs and FCHK')
        for phase in ROUTES:
            parser.add_argument('--'+phase,type=Path,nargs='+')
    fit.add_argument('--threads',type=int)
    fit.add_argument('--multiwfn')
    fit.add_argument('--settings',type=Path)
    fit.add_argument('--esp',nargs='+',choices=list(ROUTES),default=['gas'])
    fit.add_argument('--esp-only',action='store_true')
    fit.add_argument('--no-esp',action='store_true')
    for parser in (prep,calc,audit,fit):
        parser.add_argument('--out',type=Path,required=True,help="Fresh result directory")
        if parser!=prep:
            parser.add_argument('--job',type=Path,required=True,help="Folder containing job.json")
    args=p.parse_args()
    try:
        if args.action=='prepare':
            return prepare(args)
        if args.action=='run':
            execute(args)
        else:
            gather(args)
        return 0
    except (OSError,ValueError,KeyError,RuntimeError,IndexError,ImportError) as exc:
        print('REVIEW:',exc,file=sys.stderr)
        return 1


if __name__=='__main__':
    sys.exit(main())

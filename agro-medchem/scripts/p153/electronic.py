"""P1.5.3. Existing FCH/FCHK to orbital grids, VMD views or condensed atomic indices."""
import argparse
import math
import shutil
import sys
from pathlib import Path
import numpy as np

SCRIPTS=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(SCRIPTS/'p152'))
from mw import Engine,save,sha,read,table,require
sys.path.insert(0,str(SCRIPTS/'p15'))
from jobs import preflight,verify,ROUTES,WAVE,LOG
from gaussian_read import read_fchk,check_phase
from stereo_map import from_coordinates,permutation
from fields import fields,spectrum


def cli():
    p=argparse.ArgumentParser(description=__doc__)
    subs=p.add_subparsers(dest='action',required=True)
    for act in ('inspect','analyze','render','condensed'):
        c=subs.add_parser(act)
        c.add_argument('--out',type=Path,required=True)
        if act=='render':
            c.add_argument('--from',dest='previous',type=Path,required=True)
        else:
            c.add_argument('--job',type=Path)
            c.add_argument('--phase',choices=list(ROUTES),nargs='+',default=['gas'])
            source=c.add_mutually_exclusive_group(required=True)
            source.add_argument('--results',type=Path,help='P1.5.2 output or a folder of phase-named results')
            source.add_argument('--wave',type=Path,help='One existing FCH/FCHK')
            c.add_argument('--log',type=Path)
            c.add_argument('--near',type=float,default=.10,help='Adjacent spacing warning in eV')
            if act=='condensed':
                c.set_defaults(window=0,orbitals=[])
            else:
                c.add_argument('--window',type=int,default=0)
                c.add_argument('--orbitals',type=int,nargs='+',default=[])
        if act in ('analyze','condensed'):
            c.add_argument('--fukui',choices=['frozen','ow'],nargs='+',default=[])
            c.add_argument('--delta',type=float,default=.1,help='OW width, Hartree')
            c.add_argument('--threads',type=int,default=4)
            c.add_argument('--settings',type=Path)
            c.add_argument('--multiwfn')
        if act=='analyze':
            o=c.add_mutually_exclusive_group()
            o.add_argument('--frontier',action='store_true')
            o.add_argument('--levels-only',action='store_true')
            c.add_argument('--grid',choices=['low','medium','high'],default='medium')
            c.add_argument('--extent',type=float,default=8.,help='Padding in bohr for MO and OW')
        if act in ('analyze','render'):
            c.add_argument('--no-render',action='store_true')
            c.add_argument('--vmd')
            c.add_argument('--style',type=Path)
            c.add_argument('--size',type=int)
            c.add_argument('--rotate',nargs=3,type=float,metavar=('X','Y','Z'))
            c.add_argument('--zoom',type=float)
            c.add_argument('--auto-iso',action='store_true')
            for kind in ('mo','f','dd'):
                c.add_argument('--'+kind+'-iso',type=float)
                c.add_argument('--'+kind+'-colors',nargs=2,metavar=('POSITIVE','NEGATIVE'))
    return p


def input_files(args,report):
    if args.wave:
        require(len(args.phase)==1 and args.wave.suffix.lower() in WAVE,'--wave needs one phase and FCH/FCHK')
        return {args.phase[0]:[args.wave]+([args.log] if args.log else [])},None
    require(not args.log and report,'--results needs --job. Use --wave for standalone analysis')
    root=args.results.resolve(strict=True)
    if root.name=='imported' and (root.parent/'analysis/inspection.json').is_file():
        root=root.parent
    previous=None
    if (root/'analysis/inspection.json').is_file():
        previous=read(root/'analysis/inspection.json')
        prev=read(root/'inputs/preflight.json')
        require(prev['job_sha256']==report['job_sha256'],'P1.5.2 results belong to another job')
        root=root/'imported'
        require(root.is_dir(),'Specify imported results or individual single-point files')
    phases=list(args.phase)
    if previous and (previous.get('optimization') or {}).get('center_history') and 'opt' not in phases:
        phases.append('opt')
    files={p:[f for f in sorted(root.iterdir()) if f.is_file() and f.stem.lower()==p and
              f.suffix.lower() in WAVE+LOG] for p in phases}
    if previous:
        for phase,paths in files.items():
            expected=previous['files'].get(phase,[])
            require(sorted(sha(f) for f in paths)==sorted(r['sha256'] for r in expected),
                    'Changed P1.5.2 input for '+phase)
    return files,previous


def inspect(args):
    require(0<=args.window<=25 and 0<=args.near<math.inf,'Invalid window or spacing threshold')
    args.phase=[p for p in ('gas','water','opt') if p in args.phase]
    job,ms,rows,report=preflight(args.job) if args.job else (None,None,None,None)
    files,previous=input_files(args,report)
    missing=[k for k,v in files.items() if not any(p.suffix.lower() in WAVE for p in v)]
    require(not missing,'Missing wavefunction for '+str(missing))
    if job:
        audit,sources=verify(job,ms[0],files,report)
        ref=ms[0]
        name=job['reference']
        origin='verified job' if previous and previous.get('verified_for_delivery') else 'matched to template'
    else:
        require(args.wave and not args.log,'A separate log needs --job for provenance checks')
        f=args.wave.resolve(strict=True)
        rec=read_fchk(f)
        p=args.phase[0]
        check_phase(rec['route'],p)
        xyz=rec.pop('xyz')
        ref=from_coordinates(rec['z'],xyz)
        mapping=dict(row_map=list(range(1,len(xyz)+1)),equivalent_charge_required=[])
        rec.update(file=str(f),sha256=sha(f),atom_check=mapping)
        sources={p:(f,xyz,mapping)}
        name=f.stem
        origin='standalone, native rows only'
        audit=dict(files={p:[rec]})
    data=dict(schema='agro-electronic-1',molecule=name,origin=origin,phases={},
              job_sha256=report['job_sha256'] if report else None)
    for p in args.phase:
        f,xyz,m=sources[p]
        wf=next(v for v in audit['files'][p] if v['wave'])
        require(f.suffix.lower() in WAVE and sha(f)==wf['sha256'],'Wavefunction changed')
        spec=spectrum(f,args)
        idx=permutation(m)
        data['phases'][p]=dict(wave_sha256=wf['sha256'],method=wf['method'],basis=wf['basis'],
               reference_to_native=m['row_map'],xyz_A=xyz[idx].tolist(),atomic_numbers=[wf['z'][i] for i in idx],
               spectrum=spec,fields=[],warnings=['Close neighbors: '+v for v in spec['close_neighbors']])
        print(name,p,'HOMO',spec['HOMO'],'LUMO',spec['LUMO'],'gap/eV',round(spec['gap_eV'],6),flush=True)
    args.out.mkdir(parents=True)
    save(args.out/'inspection.json',audit)
    if rows:
        table(args.out/'atom-map.csv',[dict(r,**{k+'_wave_row':v['reference_to_native'][r['reference_row']-1]
              for k,v in data['phases'].items()}) for r in rows])
    return data,ref,sources


def calculate(args):
    require(args.frontier or args.levels_only or args.fukui,'Select --frontier, --levels-only or --fukui')
    require(args.frontier or args.levels_only or not (args.window or args.orbitals),'Use --frontier with orbital ranges')
    require(0<args.extent<math.inf and 0<args.delta<math.inf and args.threads>=1,'Check numerical parameters')
    args.fukui=list(dict.fromkeys(args.fukui))
    data,ref,sources=inspect(args)
    grid_mode=args.frontier or bool(args.fukui)
    engine=Engine(args.threads,args.multiwfn,args.settings) if grid_mode else None
    data.update(frontier=args.frontier,levels_only=args.levels_only,methods=args.fukui,
                grid_quality=args.grid,extent_bohr=args.extent,
                multiwfn_sha256=sha(engine.exe) if engine else None)
    for p,meta in data['phases'].items():
        dest=args.out/p
        dest.mkdir()
        fields(dest,sources[p],ref,engine,args,meta)
        require(sha(sources[p][0])==meta['wave_sha256'],'Source changed during analysis')
        print('Validated',p,len(meta['fields']),'cubes',flush=True)
    return data


def restore(args):
    prev=args.previous.resolve(strict=True)
    require(sha(prev/'analysis.json')==(prev/'analysis.sha256').read_text().strip(),'Changed analysis manifest')
    data=read(prev/'analysis.json')
    require(data['schema']=='agro-electronic-1','Expected a P1.5.3 analysis')
    args.out.mkdir(parents=True)
    def copy(rel,digest=None):
        f=(prev/rel).resolve(strict=True)
        require(prev in f.parents and not Path(rel).is_absolute() and '..' not in Path(rel).parts,'Unsafe file path')
        if digest:
            require(sha(f)==digest,'Changed input '+str(rel))
        dest=args.out/rel
        dest.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(f,dest)
    for p,meta in data['phases'].items():
        require(p in ROUTES,'Invalid phase')
        for rec in meta['fields']:
            copy(Path(p)/rec['file'],rec['sha256'])
    for rel,digest in data['auxiliary'].items():
        copy(rel,digest)
    return data


def main(args):
    if args.action=='condensed':
        from condensed import calculate_sites
        return calculate_sites(args,*inspect(args))
    if args.action=='inspect':
        data,_,_=inspect(args)
        save(args.out/'preflight.json',data)
        return
    if args.action=='analyze':
        data=calculate(args)
        data['auxiliary']={f.relative_to(args.out).as_posix():sha(f) for f in args.out.rglob('*')
                           if f.is_file() and f.suffix!='.cub'}
    else:
        data=restore(args)
    save(args.out/'analysis.json',data)
    save(args.out/'analysis.sha256',sha(args.out/'analysis.json')+'\n')
    from scene import prepare_views
    from gallery import publish
    view=prepare_views(args,data)
    publish(args.out,data,view)
    print('Output',args.out,'VMD:',view['status'])
    for phase,meta in data['phases'].items():
        for warning in meta['warnings']:
            print('WARNING',phase,warning)
    for warning in view['warnings']:
        print('WARNING',warning)


if __name__=='__main__':
    options=cli().parse_args()
    try:
        main(options)
    except Exception as exc:
        sys.exit('REVIEW: '+str(exc))

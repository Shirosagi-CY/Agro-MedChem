"""Multiwfn 3.8 RESP via internally sampled MK points, plus optional ESP grids."""
from pathlib import Path
import hashlib
import re
import os
import shutil
import subprocess
import tempfile
import numpy as np

from gaussian_io import binary
from chemistry import Review
from stereo_map import coordinates, permutation, verify_equivalence


def run_menu(exe, settings, file, out, threads, esp=False):
    out.mkdir()
    menu = ('5\n1\n2\n2\n0\n5\n12\n2\n2\n0\nq\n' if esp else
            '7\n18\n1\ny\n0\n0\nq\n')
    (out/'menu.txt').write_text(menu,encoding='ascii')
    with tempfile.TemporaryDirectory(prefix='agro_wfn_') as tmp:
        wd=Path(tmp)
        shutil.copyfile(file,wd/'phase.fch')
        cmd=[str(exe),'phase.fch','-nt',str(threads)]
        if settings:
            cmd+=['-set',str(settings)]
        cmd+=['-ESPrhoiso','0.001'] if esp else ['-ispecial','1']
        with (out/'multiwfn.log').open("xb") as log:
            result=subprocess.run(cmd,input=menu.replace('\n',os.linesep).encode('ascii'),cwd=wd,
                                  stdout=log,stderr=subprocess.STDOUT,timeout=3600)
        text=(out/'multiwfn.log').read_text(errors="replace")
        if result.returncode!=0:
            raise Review(f"Multiwfn failed in {out}, inspect log")
        if not esp:
            if ('Successfully converged' not in text or 'Stage 2' not in text or
                ('skipped since no atom' not in text and text.count('Successfully converged')<2)):
                raise Review("Unverified RESP convergence, check Multiwfn version and menu")
        for name in (['density.cub','totesp.cub'] if esp else ['phase.chg']):
            path=wd/name
            if not path.exists() or path.stat().st_size==0:
                raise Review("Multiwfn did not produce "+name)
            shutil.copyfile(path,out/name)
    return text


def cube_check(path, m, xyz, mapping):
    with path.open() as f:
        f.readline()
        f.readline()
        hdr=f.readline().split()
        n=int(hdr[0])
        axes=[f.readline().split() for _ in range(3)]
        dims=[int(a[0]) for a in axes]
        if n!=m.GetNumAtoms() or min(dims)<=1:
            raise Review("Invalid cube shape")
        rows=[f.readline().split() for _ in range(n)]
        check_rows([int(a[0]) for a in rows],np.array([a[2:5] for a in rows],float)*0.529177210903,
                   m,xyz,mapping)
        values=np.fromfile(f,sep=' ',dtype=float)
        if len(values)!=np.prod(dims) or not np.isfinite(values).all():
            raise Review("Incomplete or nonfinite cube")
    return dict(origin=hdr[1:4],axes=axes)


def check_rows(z,coords,m,xyz,mapping):
    idx=permutation(mapping)
    if (len(z)!=m.GetNumAtoms() or
        [z[j] for j in idx]!=[a.GetAtomicNum() for a in m.GetAtoms()] or
        not np.allclose(coords,xyz,rtol=0,atol=.00015)):
        raise Review("Multiwfn atom order, element or coordinates differ from input FCHK")


def fit_one(exe,settings,source,m,folder,threads,charge):
    from rdkit import Chem
    file,xyz,mapping=source
    log=run_menu(exe,settings,file,folder,threads)
    rows=[l.split() for l in (folder/'phase.chg').read_text().splitlines() if l.strip()]
    if not all(len(r)==5 for r in rows):
        raise Review("Unexpected Multiwfn charge table")
    z=[Chem.GetPeriodicTable().GetAtomicNumber(r[0].capitalize()) for r in rows]
    check_rows(z,np.array([r[1:4] for r in rows],float),m,xyz,mapping)
    q=np.array([float(r[-1]) for r in rows])[permutation(mapping)]
    if not np.isfinite(q).all() or abs(float(q.sum())-charge)>1e-5:
        raise Review("Nonfinite atomic charge or wrong net charge")
    verify_equivalence(mapping,q)
    stats=re.findall(r'\bRMSE:\s+(\S+)\s+RRMSE:\s+(\S+)',log)
    if not stats or not np.isfinite(np.asarray(stats[-1],float)).all():
        raise Review("No finite RESP fit statistics")
    return q,dict(rmse=float(stats[-1][0]),rrmse=float(stats[-1][1]),charge_sum=float(q.sum()))


def distribute(job,mols,gas,water):
    """Keep each target's P0 coordinates and order. Values indexed in representative order."""
    result=[]
    for member,m in zip(job['members'],mols):
        mapping=member['mapping']
        perm=permutation(mapping)
        if len(perm)!=m.GetNumAtoms() or len(gas)!=len(perm) or len(water)!=len(perm):
            raise Review("Incomplete charge map")
        for q in (gas,water):
            if not np.isfinite(q).all() or abs(sum(q)-job['charge'])>1e-5:
                raise Review("Invalid phase charges")
            verify_equivalence(mapping,q)
        mixed=.5*gas+.5*water
        charges=np.zeros(len(perm))
        charges[perm]=mixed
        if abs(float(charges.sum())-job['charge'])>1e-5 or not np.array_equal(charges[perm],mixed):
            raise Review("Charge assignment failed")
        records=[]
        for j,k in enumerate(np.argsort(perm)):
            atom=m.GetAtomWithIdx(j)
            records.append(dict(molecule=member['name'],member_row=j+1,reference_row=int(k)+1,
                                element=atom.GetSymbol(),parent_row=(atom.GetNeighbors()[0].GetIdx()+1
                                if atom.GetAtomicNum()==1 else ''),gas_e=f"{gas[k]:.10f}",
                                water_e=f"{water[k]:.10f}",resp2_e=f"{charges[j]:.11f}"))
        result.append((records,charges))
    return result


def analyze(args,job,mols,sources,save,table):
    if args.esp_only and args.no_esp:
        raise Review("Choose RESP, ESP or both")
    need=set() if args.esp_only else {'gas','water'}
    if not args.no_esp:
        need.update(args.esp)
    if need-set(sources):
        raise Review("Provide complete .fch/.fchk wavefunctions for "+str(sorted(need-set(sources))))
    exe=binary(args.multiwfn or os.getenv('MULTIWFN_EXE'),['Multiwfn','Multiwfn_noGUI','multiwfn'])
    settings=args.settings.resolve() if args.settings else exe.parent/'settings.ini'
    if args.settings and not settings.is_file():
        raise Review("Missing Multiwfn settings file")
    if not settings.is_file():
        settings=None
    threads=args.threads if args.threads is not None else job['resources']['nprocshared']
    if threads<1:
        raise Review("Invalid thread count")
    metrics=dict(executable=str(exe),threads=threads,settings=str(settings) if settings else None,
                 reference=job['reference'],esp={},resp={})
    if not args.esp_only:
        phases={}
        for phase in ('gas','water'):
            phases[phase],metrics['resp'][phase]=fit_one(exe,settings,sources[phase],mols[0],
                                                        args.out/('resp-'+phase),threads,job['charge'])
        results=distribute(job,mols,phases['gas'],phases['water'])
        for i,(rows,q) in enumerate(results):
            table(args.out/f'member-{i}-resp2.csv',rows)
            lines=[f"{r['element']:<3} {x:14.8f} {y:14.8f} {z:14.8f} {v:16.11f}\n"
                   for r,(x,y,z),v in zip(rows,coordinates(mols[i]),q)]
            save(args.out/f'member-{i}-resp2.chg',''.join(lines))
        metrics.update(delta=.5,charge_coordinates=('individual selected poses (angstrom)'
                       if job.get('origin')=='confirmed_pose' else 'individual P0 templates (angstrom)'),
                       members=[v['name'] for v in job['members']])
        # Bind new charge results to their exact templates, audit and raw fits.
        metrics['job_sha256']=hashlib.sha256((args.job/'job.json').read_bytes()).hexdigest()
        metrics['fit_sha256']={
            name:hashlib.sha256((args.out/name).read_bytes()).hexdigest()
            for name in ('inspection.json','resp-gas/phase.chg','resp-water/phase.chg')}
    if not args.no_esp:
        for phase in dict.fromkeys(args.esp):
            src,coords,mapping=sources[phase]
            folder=args.out/('esp-'+phase)
            run_menu(exe,settings,src,folder,threads,True)
            grids=[cube_check(folder/f,mols[0],coords,mapping) for f in ('density.cub','totesp.cub')]
            if grids[0]!=grids[1]:
                raise Review("Density and ESP grids differ")
            metrics['esp'][phase]=dict(units='atomic units',density_iso=.001,
                                        domain='around density isosurface',grid=grids[0],
                                        cube_order='FCHK, see inspection.json')
    save(args.out/'analysis.json',metrics)
    print('Finished',args.out)

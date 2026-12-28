"""Opt-in, post-DFT only. Validate an existing FCHK, then write orbital and/or Fukui grids."""
from pathlib import Path
import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
import numpy as np

from prepare import load_job, sha, save, table, ensure
from gaussian_io import binary
from gaussian_read import inspect_files, read_fchk
from multiwfn_io import cube_check

EV=27.211386245988


def run(exe,ini,source,out,menu,threads):
    out.mkdir()
    save(out/'menu.txt',menu)
    with tempfile.TemporaryDirectory(prefix='agro_electron_') as tmp:
        wd=Path(tmp)
        shutil.copyfile(source,wd/'input.fch')
        cmd=[str(exe),'input.fch','-nt',str(threads)]
        if ini:
            cmd+=['-set',str(ini)]
        with (out/'multiwfn.log').open('xb') as log:
            r=subprocess.run(cmd,cwd=wd,input=menu.replace('\n',os.linesep).encode('ascii'),
                             stdout=log,stderr=subprocess.STDOUT,timeout=3600)
        ensure(r.returncode==0,'Multiwfn failed. Check '+str(out/'multiwfn.log'))
        for file in wd.glob('*.cub'):
            shutil.copyfile(file,out/file.name)
    return (out/'multiwfn.log').read_text(errors='replace')


def grid(file):
    with file.open() as stream:
        header=[stream.readline() for _ in range(6)]
        header.extend(stream.readline() for _ in range(int(header[2].split()[0])))
        values=np.fromfile(stream,sep=' ')
    return header,values


def frozen_grids(orbital,folder):
    folder.mkdir()
    header,h=grid(orbital/'HOMO.cub')
    _,l=grid(orbital/'LUMO.cub')
    minus,plus=h*h,l*l
    for key,vals in functions(plus,minus).items():
        with (folder/(key+'.cub')).open('x',newline='\n') as f:
            f.write('Frozen orbital approximation '+key+'\n'+''.join(header[1:]))
            nz=int(header[5].split()[0])
            for section in vals.reshape(-1,nz):
                for i in range(0,nz,6):
                    f.write(' '.join('%.8e'%v for v in section[i:i+6])+'\n')


def functions(plus,minus):
    return {'f+':plus,'f-':minus,'f0':(plus+minus)*.5,'DD':plus-minus}


def validate(folder,expected,mol,xyz,mapping):
    grids=[cube_check(folder/(name+'.cub'),mol,xyz,mapping) for name in expected]
    ensure(all(g==grids[0] for g in grids),'Cube grid origins or axes differ')
    basis=np.array([a[1:4] for a in grids[0]['axes']],float)
    ensure(np.isfinite(np.array(grids[0]['origin'],float)).all() and np.isfinite(basis).all()
           and abs(np.linalg.det(basis))>1e-12,'Bad grid origin/spacing')
    return grids[0]


def viewer(out,files,moiso,ddiso):
    lines=['# Run from VMD with source /path/to/view.vmd',
           'unset -nocomplain agro_grid',
           'set agro_dir [file dirname [file normalize [info script]]]',
           'proc agro_show {key {value 0}} {','  global agro_dir agro_grid',
           '  if {![info exists agro_grid($key)]} {error "Unknown grid. See grids.csv"}',
           '  lassign $agro_grid($key) file level signed',
           '  if {$value > 0} {set level $value}',
           '  set m [mol new [file join $agro_dir $file] type cube waitfor all]',
           '  mol delrep 0 $m','  mol representation CPK 0.8 0.3 28 22',
           '  mol color Element','  mol selection all','  mol material Opaque','  mol addrep $m',
           '  foreach {sign color} {1 0 -1 1} {',
           '    if {$sign < 0 && !$signed} {continue}',
           '    mol representation Isosurface [expr {$sign*$level}] 0 0 0 1 1',
           '    mol color ColorID $color','    mol material Transparent','    mol addrep $m',
           '  }','  mol rename $m $key','  return $m','}']
    data=[]
    for p in files:
        tag=p.stem
        mo=p.parent.name=='orbitals'
        iso=moiso if mo else ddiso
        file=p.relative_to(out).as_posix()
        signed=mo or tag.endswith('DD')
        lines.append('set agro_grid('+tag+') [list {'+file+'} '+str(iso)+' '+str(int(signed))+']')
        data.append(dict(grid=tag,file=file,isovalue=iso,negative=signed,sha256=sha(p)))
    lines+=['axes location Off','color Display Background white','display projection Orthographic',
            'agro_show '+data[0]['grid'],'puts "agro_show keys: [array names agro_grid]"']
    table(out/'grids.csv',data)
    save(out/'view.vmd','\n'.join(lines)+'\n')


def calculate(args):
    ensure(args.frontier or args.fukui,'Enable --frontier and/or --fukui')
    ensure(args.wave.suffix.lower() in ('.fch','.fchk'),'Supply a wavefunction with virtual orbitals')
    ensure(args.threads>0 and 0<=args.window<=25 and (not args.window or args.frontier),'Invalid window/threads')
    ensure(all(np.isfinite(x) and x>0 for x in (args.delta,args.mo_iso,args.dd_iso)),'Invalid width or isovalue')
    job,mols=load_job(args.job)
    wave=args.wave.resolve(strict=True)
    h=sha(wave)
    inputs=[wave]+([args.log] if args.log else [])
    audit,sources=inspect_files(job,mols[0],{args.phase:inputs})
    _,xyz,mapping=sources[args.phase]
    homo,eps=read_fchk(wave,frontier=True)
    begin,end=homo-args.window,homo+1+args.window
    ensure(begin>=1 and end<=len(eps),'Orbital range outside FCHK')
    exe=binary(args.multiwfn or os.getenv('MULTIWFN_EXE'),['Multiwfn','Multiwfn_noGUI','multiwfn'])
    ini=args.settings.resolve() if args.settings else exe.parent/'settings.ini'
    if not ini.is_file():
        ensure(not args.settings,'Missing settings file')
        ini=None
    out=args.out
    out.mkdir(parents=True,exist_ok=False)
    save(out/'.agro-medchem-run.json',dict(stage='P1.5 optional post-DFT'))
    gap=float(eps[homo]-eps[homo-1])
    summary=dict(reference=job['reference'],job_sha256=sha(args.job/'job.json'),wave_sha256=h,phase=args.phase,
                 source=str(wave),inspection=audit,grid_order='native wavefunction',mapping=mapping,
                 multiwfn_sha256=sha(exe),settings_sha256=sha(ini) if ini else None,
                 HOMO=homo,LUMO=homo+1,HOMO_eV=float(eps[homo-1]*EV),LUMO_eV=float(eps[homo]*EV),
                 gap_hartree=gap,gap_eV=gap*EV,grid=args.grid,fukui=args.fukui)
    rows=[]
    for i in range(begin,end+1):
        label=('HOMO' if i==homo else 'LUMO' if i==homo+1 else
               'HOMO-'+str(homo-i) if i<homo else 'LUMO+'+str(i-homo-1))
        rows.append(dict(index=i,label=label,occupation=2 if i<=homo else 0,
                         hartree=float(eps[i-1]),eV=float(eps[i-1]*EV)))
    table(out/'levels.csv',rows)
    files=[]
    mo=out/'orbitals'
    if args.frontier or args.fukui=='frozen':
        menu=f'200\n3\n{begin}-{end}\n{args.grid}\n1\n0\nq\n'
        run(exe,ini,wave,mo,menu,args.threads)
        for r in rows:
            src=mo/('orb%06d.cub'%r['index'])
            ensure(src.is_file(),'Expected orbital grid missing. Check menu and version.')
            target=mo/(r['label']+'.cub')
            src.rename(target)
            files.append(target)
        summary['orbital_grid']=validate(mo,[r['label'] for r in rows],mols[0],xyz,mapping)
    if args.fukui:
        folder=out/args.fukui
        prefix=''
        if args.fukui=='ow':
            prefix='OW_'
            menu=f'22\n4\n{args.delta:.10f}\n5\n7\n{args.grid}\n5\n6\n7\n8\n0\n0\nq\n'
            log=run(exe,ini,wave,folder,menu,args.threads)
            actual=re.search(r'Delta parameter:\s*([+\-.\dEe]+)\s*a.u.',log)
            ensure(actual and abs(float(actual[1])-args.delta)<=5.1e-7,'Check OW width in log')
            weights=re.findall(r'Orbital\s+(\d+)\s*(?:\([^)]*\))?\s+Weight:\s*([\d.]+)\s*%',log)
            ensure(weights and {homo,homo+1}<=set(int(i) for i,w in weights),'Missing orbital weight report')
            table(folder/'weights.csv',[dict(index=i,printed_percent=w) for i,w in weights])
            summary['delta_hartree']=args.delta
        else:
            frozen_grids(mo,folder)
        tags=[prefix+k for k in ('f+','f-','f0','DD')]
        summary['fukui_grid']=validate(folder,tags,mols[0],xyz,mapping)
        plus,minus=(grid(folder/(k+'.cub'))[1] for k in tags[:2])
        for tag in ['f0','DD']:
            data=grid(folder/(prefix+tag+'.cub'))[1]
            expected=functions(plus,minus)[tag]
            err=float(np.max(np.abs(data-expected)))
            ensure(err<=max(1e-10,float(np.max(np.abs(plus)+np.abs(minus)))*.00003),'Inconsistent '+tag+' field')
            summary[tag+'_max_abs_residual']=err
        files.extend([folder/(tag+'.cub') for tag in reversed(tags)])
    viewer(out,files,args.mo_iso,args.dd_iso)
    ensure(sha(wave)==h,'Wavefunction changed during analysis')
    save(out/'electronic.json',summary)
    print(job['reference'],args.phase,'HOMO',homo,'LUMO',homo+1,'gap/eV',round(gap*EV,6),len(files),'grids')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for opt in ('job','wave','out','log','multiwfn','settings'):
        p.add_argument('--'+opt,type=Path,required=opt in ('job','wave','out'))
    p.add_argument('--phase',choices=['opt','gas','water'],default='gas')
    p.add_argument('--frontier',action='store_true')
    p.add_argument('--window',type=int,default=0,help='Extra orbitals on each side')
    p.add_argument('--fukui',choices=['ow','frozen'])
    p.add_argument('--delta',type=float,default=.1,help='OW width in hartree')
    p.add_argument('--grid',type=int,choices=(1,2,3),default=2)
    p.add_argument('--threads',type=int,default=2)
    p.add_argument('--mo-iso',type=float,default=.05)
    p.add_argument('--dd-iso',type=float,default=.001)
    try:
        calculate(p.parse_args())
    except (ValueError,KeyError,OSError,IndexError,RuntimeError,subprocess.TimeoutExpired) as exc:
        sys.exit('REVIEW: '+str(exc))

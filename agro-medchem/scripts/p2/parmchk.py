"""Use an existing AmberTools installation without modifying its environment or files."""
from pathlib import Path
import os
import re
import subprocess
import shutil
import numpy as np
from mw import require,sha,save,read,scratch
from poses import csvrows,validate_xyz
from stereo_map import labels
import gaff
import frcmod
import topology as top

RUNS={'all':'Y','supplement':'N'}


def installation(home):
    ext='.exe' if os.name=='nt' else ''
    exe='parmchk2'+ext
    if not home:
        home=os.environ.get('AMBERHOME') or os.environ.get('AMBERCLASSICHOME')
    if not home:
        found=shutil.which(exe)
        if found:
            home=Path(found).parent.parent
        elif os.name=='nt' and os.environ.get('LOCALAPPDATA'):
            home=Path(os.environ['LOCALAPPDATA'])/'agro-medchem'/'ambertools26-standalone'
    require(home,'Specify --amber-home pointing to AmberTools (bin and dat)')
    home=Path(home).resolve(strict=True)
    paths=dict(executable=home/'bin'/exe,gaff2=home/'dat/leap/parm/gaff2.dat',
               correspondences=home/'dat/antechamber/PARMCHK.DAT',
               empirical=home/'dat/antechamber/PARM_BLBA_GAFF2.DAT')
    for file in paths.values():
        require(file.is_file(),'Missing AmberTools file '+str(file))
    lib=frcmod.library(paths['gaff2'])
    flags={}
    for s in paths['correspondences'].read_text(encoding='ascii',errors='replace').splitlines():
        fields=s.split()
        if fields and fields[0]=='PARM':
            flags[fields[1]]=int(fields[2])==1
    env=dict(os.environ,AMBERHOME=str(home),AMBERCLASSICHOME=str(home),LC_ALL='C')
    # Some builds call "cp -f" when de-duplicating the -a Y file.
    if os.name=='nt' and not shutil.which('cp.exe'):
        cp=Path(os.environ.get('ProgramFiles','C:/Program Files'))/'Git/usr/bin'
        if (cp/'cp.exe').is_file():
            env['PATH']=env.get('PATH','')+os.pathsep+str(cp)
    if os.name=='nt' and shutil.which('cp.exe',path=env.get('PATH')):
        paths['cp']=Path(shutil.which('cp.exe',path=env['PATH']))
    evidence=dict(home=str(home),files={k:dict(path=str(v),sha256=sha(v)) for k,v in paths.items()},
                  reference=gaff.REF,profile=gaff.VERSION,parameter_sha256=gaff.PARAMS)
    if (home/'BUILD.json').is_file():
        evidence['build']=read(home/'BUILD.json')
    return paths['executable'],env,lib,flags,evidence


def run(exe,env,ac,folder):
    """Keep tool-created files (including ANTECHAMBER.FRCMOD) out of the P2 inputs."""
    commands=[]
    for name,all_params in RUNS.items():
        args=[str(exe),'-i','typed.ac','-f','ac','-s','2','-a',all_params,'-w','Y','-o',name+'.frcmod']
        with scratch('p221_') as temp:
            shutil.copyfile(ac,temp/'typed.ac')
            result=subprocess.run(args,cwd=temp,env=env,stdin=subprocess.DEVNULL,stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,timeout=120,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
            log=result.stdout.decode(errors='replace').replace('\r','')
            save(folder/(name+'.log'),log)
            file=temp/(name+'.frcmod')
            require(result.returncode==0 and not re.search(r'(?im)^\s*(?:warning|fatal|error)\b',log)
                    and file.is_file() and sha(temp/'typed.ac')==sha(ac),
                    'parmchk2 failed, see '+str(folder/(name+'.log')))
            shutil.copyfile(file,folder/file.name)
        commands.append(args)
    save(folder/'commands.json',commands)
    return frcmod.read_pair(folder)


def validate_ac(path,p,types,bonds):
    require(gaff.ac_types(path,p['xyz'],p['names'],bonds)==types,'AC type differs from Sobtop')
    lines=path.read_text(encoding='ascii').splitlines()
    obs=[]
    for line in lines:
        if line.startswith('ATOM'):
            tokens=line[22:].split()
            require(len(tokens)==6 and float(tokens[-2])==0 and tokens[-1]==types[len(obs)],
                    'Bad AC residue, charge or type columns')
            obs.append(list(map(float,tokens[1:4])))
        if line.startswith('BOND'):
            tokens=line.split()
            i,j=map(int,tokens[2:4])
            require(tokens[5:]==[p['names'][i-1],p['names'][j-1]],'AC bond label mismatch')
    require(set(bonds)==p['graph']['bonds'] and len(obs)==len(types),'AC graph changed')
    xyz=np.array(obs)
    validate_xyz(p['mol'],xyz)
    return float(np.max(abs(xyz-p['xyz'])))


def inputs(src,p,lib,flags):
    rows=csvrows(src/'atom-map.csv')
    types=[r['gaff2_type'] for r in rows]
    require(set(types)<=set(flags),'Missing types in PARMCHK.DAT')
    check=read(src/'conversion.json')
    require(check['pose_sha256']==sha(p['source']/'pose.sdf') and
            check['atoms_sha256']==sha(p['source']/'atoms.csv') and check['mol2_sha256']==sha(src/'lig.mol2'),
            'Wrong source pose or MOL2')
    bonds={(i,j):v for i,j,v in check['bond_orders']}
    ac=src/'raw/typed.ac'
    error=validate_ac(ac,p,types,bonds)
    order,_,atoms,at,entries=top.read_raw(src,p,types)
    # Recheck the original, unrounded Amber library, including wildcards and complete Fourier series.
    top.audit(p,types,atoms,at,entries,lib)
    for i,r in enumerate(rows,1):
        require(int(r['gro_row'])==int(r['member_row'])==int(r['itp_row'])==i and
                order[int(r['sobtop_row'])-1]==i and r['atom']==p['names'][i-1] and
                r['reference_row']==str(p['rows'][i-1]['reference_row']),'Atom row conflict')
        if r['element']=='H':
            require([int(r['parent_row'])]==p['near'][i] and
                    rows[int(r['parent_row'])-1]['reference_row']==r['reference_parent'],'Hydrogen parent conflict')
        r['parmchk2_input_row']=i
    evidence=dict(cip=labels(p['mol']),atom_count=len(rows),hydrogens=sum(r['element']=='H' for r in rows),
                  pose_id=p['pose_id'],max_ac_component_error_A=error,ac_sha256=sha(ac),
                  atoms_sha256=check['atoms_sha256'],pose_sha256=check['pose_sha256'],
                  pairs14=len(entries['pairs']),proper_terms=len(entries['propers']))
    return types,rows,at,entries,top.signature(p,atoms,at,entries),evidence

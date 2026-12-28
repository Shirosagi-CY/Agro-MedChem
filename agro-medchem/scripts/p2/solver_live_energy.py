"""gmx_MMPBSA 1.7.1 Amber entry point. Preserve independent PB/GB radii from validated PRMTOPs."""
from pathlib import Path
import os
import subprocess


def namelist(model,n):
    if model not in ('PB','GB') or int(n)!=n or n<1:
        raise ValueError('Expected PB/GB and a positive frame count')
    radius,solver = (5, '&pb\n ipb=2, inp=1, radiopt=0, istrng=0.154, indi=1.0, exdi=78.5,') if model=='PB' else (
        3, '&gb\n igb=5, saltcon=0.154, intdiel=1.0, extdiel=78.5,')
    return f"""Single-trajectory {model} in kcal/mol. No entropy correction.
&general
 startframe=1, endframe={n}, interval=1,
 temperature=300.0, PBRadii={radius}, verbose=2, keep_files=1,
/
{solver}
/
&decomp
 idecomp=2, dec_verbose=1, print_res="all",
/
"""


def invoke(folder,exe,top,trj,rec,lig,*,ranks=1,mpi='mpirun'):
    if not 1<=ranks<=16:
        raise ValueError('Choose 1 to 16 MPI ranks')
    # gmx_MMPBSA reserves COM.prmtop/REC.prmtop/LIG.prmtop in its working directory.
    # Never expose original topologies to its cleanup or file-renaming logic.
    import shutil
    inputs = folder/'inputs'
    inputs.mkdir()
    copies = {}
    for k in ('COM','REC','LIG'):
        dest = inputs/('source_'+k+'.prmtop')
        shutil.copyfile(top[k],dest)
        copies[k] = dest.absolute()
    top = copies
    command = ([str(mpi),'-np',str(ranks),'--bind-to','none'] if ranks>1 else []) + [
        str(exe), '-nogui','--no-error-bundle','--progress-style','none',
        '-i','model.in','-cp',str(top['COM']),'-rp',str(top['REC']),'-lp',str(top['LIG']),
        '-cm',rec,lig,'-ct',str(trj),'-o','summary.dat','-do','decomposition.dat',
        '-eo','raw-terms.csv','-deo','raw-residues.csv']
    with (folder/'engine.log').open('xb') as log:
        log.write((' '.join(command)+'\n').encode('utf8'))
        log.flush()
        env = dict(os.environ,OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',
                   PYTHONNOUSERSITE='1',PYTHONPATH='',LC_ALL='C')
        r = subprocess.run(command,cwd=folder,env=env,stdin=subprocess.DEVNULL,
                           stdout=log,stderr=subprocess.STDOUT)
    if r.returncode:
        raise RuntimeError(f'Energy backend exited {r.returncode}, see {folder}/engine.log')
    return command

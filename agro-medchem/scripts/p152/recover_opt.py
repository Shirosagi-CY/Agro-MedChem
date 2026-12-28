"""Re-evaluate an unstamped optimization after interrupted verification, without executing Gaussian."""
from pathlib import Path
import argparse,subprocess,tempfile
import jobs
from mw import read,require,save,sha
from gaussian_io import binary


def recover(jobdir,attempt,formchk):
    job,mols,rows,report=jobs.preflight(jobdir)
    expected=dict(job_sha256=report['job_sha256'],gjf=report['stages']['opt']['sha256'],parent=None)
    require(not (attempt/'complete.json').exists() and not attempt.is_symlink() and
            read(attempt/'start.json')['identity']==expected and sha(attempt/'opt.gjf')==expected['gjf'],
            'Wrong job or previously accepted optimization')
    files=[attempt/('opt'+ext) for ext in ['.gjf','.log','.chk','.fchk']]
    hashes={f.name:sha(f) for f in files}
    with tempfile.TemporaryDirectory(dir=str(attempt)) as td:
        dest=Path(td).resolve()/'rebuilt.fchk'
        subprocess.run([str(binary(formchk,['formchk'])),str(files[2].resolve()),str(dest)],
                       cwd=td,stdin=subprocess.DEVNULL,check=True)
        require(sha(dest)==hashes['opt.fchk'],'CHK and formatted checkpoint differ')
    data,_=jobs.verify(job,mols[0],{'opt':[files[1],files[3]]},report)
    require(data['optimization'] and hashes=={f.name:sha(f) for f in files},'Missing proof or unstable inputs')
    save(attempt/'complete.json',dict(identity=expected,files=hashes,revalidated=data['optimization']))
    print('Revalidated',data['optimization'])


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--job',type=Path,required=True)
    cli.add_argument('--attempt',type=Path,required=True)
    cli.add_argument('--formchk')
    opt=cli.parse_args()
    recover(opt.job,opt.attempt,opt.formchk)

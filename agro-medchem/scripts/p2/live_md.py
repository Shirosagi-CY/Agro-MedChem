"""Real, serial Pyd / 3ABV mode B pipeline. Assembly alone never launches mdrun."""
from pathlib import Path
import argparse
import shutil
import json
import assets_live_md as assets
import bundle_live_md as bundle
from mw import save, require


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    commands=parser.add_subparsers(dest='cmd',required=True)
    p=commands.add_parser('pack',help='Collect hash-pinned parameter inputs from the Windows archive')
    p.add_argument('--dry',type=Path,default=Path('P245-Windows/repaired'))
    p.add_argument('--draft',type=Path,default=Path('P222-Windows/ligands'))
    p.add_argument('--ff',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    for cmd in ('inspect','assemble','run','status','extract'):
        p=commands.add_parser(cmd)
        if cmd in ('assemble','inspect'):
            p.add_argument('--assets',type=Path,default=Path('live-tests/md/assets'))
            p.add_argument('--job',type=Path,default=Path('live-pose/qm'))
            p.add_argument('--out',type=Path,required=cmd=='assemble')
        else:
            p.add_argument('--root',type=Path,default=Path('live-md'))
        if cmd in ('assemble','run','extract'):
            p.add_argument('--gmx',default='gmx')
        if cmd=='assemble':
            p.add_argument('--analysis',type=Path,default=Path('live-dft/charges'))
            p.add_argument('--route',choices=['standard','short'],default='standard')
            p.add_argument('--barostat',choices=['auto','Berendsen','C-rescale'],default='auto')
            p.add_argument('--seed',type=int,default=20261225)
        if cmd=='run':
            p.add_argument('--review',type=Path,required=True)
            p.add_argument('--execute',action='store_true',required=True)
            p.add_argument('--threads',type=int,default=6)
            p.add_argument('--gpu',choices=['auto','gpu','cpu'],default='auto')
            p.add_argument('--gpu-id',type=int)
            p.add_argument('--resume',action='store_true')
            p.add_argument('--em3-cpu',action='store_true',help='Use CPU reproducible mode for EM3 only')
            p.add_argument('--until',choices=['em1','em2','em3','nvt','npt1','npt2','npt3','npt','prod'],default='prod')
        if cmd=='extract':
            p.add_argument('--member',choices=assets.MEMBERS,required=True)
            p.add_argument('--out',type=Path,required=True)
    a=parser.parse_args()
    if hasattr(a,'gmx'):
        exe=shutil.which(a.gmx)
        require(exe,'GROMACS not found')
        a.gmx=Path(exe).absolute()
    if a.cmd=='pack':
        data=assets.pack(a)
    elif a.cmd=='inspect':
        data=assets.inspect(assets.library(a.assets),a.job)[1]
        if a.out:
            save(a.out,data)
    elif a.cmd=='assemble':
        data=bundle.assemble(a)
    else:
        import runner_live_md as runner
        data={'run':runner.run,'status':runner.status,'extract':runner.extract}[a.cmd](a)
    print(json.dumps(data,indent=2,ensure_ascii=False))


if __name__=='__main__':
    main()

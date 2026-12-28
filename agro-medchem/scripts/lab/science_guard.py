"""Defense in depth for the bundled Python tools, not a native process sandbox."""
import os
from pathlib import Path
import re
import shlex
import shutil
import stat
import sys
import science as sc


def check_tree(root):
    for directory,folders,files in os.walk(root,followlinks=False):
        for name in folders+files:
            p=Path(directory)/name
            if sc._link(p) or not (p.is_dir() or stat.S_ISREG(p.stat().st_mode)):
                raise ValueError('任务中不允许软链接、硬链接、重解析点或设备文件')
            if p.is_file() and p.suffix.lower() in ('.itp','.top'):
                # GROMACS can itself follow includes, outside Python's open calls.
                with p.open('r',encoding='utf8',errors='replace') as f:
                    for line in f:
                        m=re.match(r'\s*#\s*include\s*["<]([^">]+)',line)
                        if not m:
                            continue
                        inc=m.group(1).replace('\\','/')
                        q=Path(inc)
                        if q.is_absolute() or ':' in inc or root not in (p.parent/q).resolve().parents:
                            raise ValueError('拓扑 include 必须限于所选目录或本机标准力场名称')


def guard(inputs,results,wd):
    """A project manifest is data. It cannot grant new file or executable access."""
    home=Path.home()
    state=home/'.agro-medchem'
    allowed=[inputs,results,sc.SCRIPTS.parent,Path(sys.prefix),Path(sys.base_prefix),
             home/'.cache/codex-runtimes/codex-primary-runtime/dependencies']
    if os.name=='nt':
        for var in ('WINDIR','ProgramFiles','ProgramFiles(x86)','ProgramW6432'):
            if os.getenv(var):
                allowed.append(Path(os.environ[var]))
        if os.getenv('LOCALAPPDATA'):
            base=Path(os.environ['LOCALAPPDATA'])/'agro-medchem'
            allowed.extend(base/k for k in ('parmed-4.3.1-p292','ambertools26-p222','ambertools26-standalone'))
    else:
        allowed.extend(Path(f) for f in ('/usr','/lib','/lib64','/etc/fonts','/etc/ld.so.cache',
                                       '/etc/localtime','/proc/meminfo','/proc/cpuinfo','/proc/stat',
                                       '/proc/self/status','/sys/devices/system/cpu','/opt'))
    for var in ('AGRO_PARMED_DIR','SOBTOP_DIR','AMBERHOME','AMBERCLASSICHOME','AGRO_AMBER230_HOME',
                'MGLTOOLS_HOME','XTBHOME','GMXLIB','XTBPATH','GAUSS_EXEDIR','GAUSS_BSDDIR'):
        if os.getenv(var):
            allowed.extend(Path(f) for f in os.environ[var].split(os.pathsep) if f)
    for var in ('OBABEL','VINA_EXE','GAUSSIAN_EXE','VMD_EXE','XTB_EXE','SAR_NODE',
                'AGRO_PYMOL_PYTHON','MULTIWFN_EXE'):
        if os.getenv(var):
            x=Path(os.environ[var])
            if x.is_absolute():
                allowed.append(x.parent)
    for command in ('gmx','gmx_mpi','vina','obabel','g16','g09','formchk','Multiwfn',
                    'Multiwfn_noGUI','multiwfn','vmd','sobtop','parmchk2','xtb','node','nvidia-smi',
                    'cuobjdump','amber_MMPBSA','atomtype','pythonsh','prepare_receptor4.py'):
        name=shutil.which(command)
        if name:
            d=Path(name).resolve().parent
            allowed.append(d)
            if command.startswith('gmx'):
                allowed.extend([d.parent/'share/gromacs',d.parent/'lib'])
    libraries=tuple({d.resolve() for d in allowed if d.is_absolute() and d.parent!=d and d!=home})
    write_flags=os.O_WRONLY|os.O_RDWR|os.O_CREAT|os.O_TRUNC|os.O_APPEND
    def file_access(raw,write):
        if raw is None or isinstance(raw,int):
            return
        raw=os.fsdecode(raw)
        if raw==os.devnull or (os.name=='nt' and raw.lower()=='nul'):
            return
        path=Path(raw).resolve()
        if path==results or results in path.parents:
            return
        # Slot files are the established cross-process machine guard. No chemistry data.
        if path==state or (path.parent==state and path.name in ('slots','md-worker.lock')) or (
                path.parent==state/'slots' and re.fullmatch(r'\d{1,2}\.lock',path.name)):
            return
        if not write and any(path==base or base in path.parents for base in libraries):
            return
        raise PermissionError('阻止访问当前任务以外的文件 · '+path.name)
    def hook(event,args):
        if event=='open':
            file_access(args[0],bool(args[2] & write_flags))
        elif event in ('os.listdir','os.scandir'):
            file_access(args[0],False)
        elif event in ('os.remove','os.mkdir','os.rmdir','os.chmod','os.utime','os.truncate'):
            file_access(args[0],True)
        elif event=='os.rename':
            file_access(args[0],True)
            file_access(args[1],True)
        elif event in ('os.link','os.symlink','os.system','os.exec','os.startfile'):
            raise PermissionError('禁止链接或外部命令')
        elif event=='subprocess.Popen':
            exe,argv,cwd,_env=args
            if exe is None:  # Windows CreateProcess may supply just a quoted command line.
                exe=shlex.split(argv,posix=False)[0].strip('"') if isinstance(argv,str) else argv[0]
            binary=Path(shutil.which(os.fsdecode(exe)) or os.fsdecode(exe)).resolve()
            if inputs in binary.parents or (results in binary.parents and not
                    (wd in binary.parents and binary.stem.lower() in ('sobtop','atomtype','multiwfn','multiwfn_nogui'))):
                raise PermissionError('禁止使用任务文件作为可执行程序')
            file_access(binary,False)
            if cwd:
                file_access(cwd,False)
    sys.addaudithook(hook)


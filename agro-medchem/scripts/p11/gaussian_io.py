"""Local Gaussian input generation and serial execution. Does not run on import."""
import ctypes
import os
import platform
import re
import shutil
import subprocess
from pathlib import Path
import psutil
from rdkit import Chem

ROUTES = {
    'opt': '#p opt freq b3lyp em=gd3bj def2svp',
    'gas': '#p m062x em=gd3 def2tzvp geom=allcheck',
    'water': '#p m062x em=gd3 def2tzvp scrf=(smd,solvent=water) geom=allcheck',
}


def resources(mem=None, cores=None):
    total = psutil.virtual_memory().total
    if os.name == 'nt':
        kb = ctypes.c_ulonglong()
        if ctypes.windll.kernel32.GetPhysicallyInstalledSystemMemory(ctypes.byref(kb)):
            total = kb.value * 1024
    physical = psutil.cpu_count(logical=False)
    if not physical and cores is None:
        raise ValueError("Physical core count unavailable. Specify --cores explicitly.")
    available = psutil.virtual_memory().available / 2**30
    installed = total / 2**30
    memory = max(1, int(installed // 2)) if mem is None else mem
    threads = max(1, physical // 2) if cores is None else cores
    if memory < 1 or threads < 1:
        raise ValueError("Expected positive memory and core count")
    return dict(platform=platform.system(), physical_cores=physical,
                ram_GiB=round(installed, 3), free_at_generation_GiB=round(available, 2),
                mem_gb=memory, nprocshared=threads, check_free_memory=available < memory)


def gjf(mol, info, routes, title):
    from gaussian_read import check_phase
    result = {}
    for phase in ROUTES:
        route = " ".join(routes[phase].split())
        check_phase(route,phase)
        if not route.startswith('#') or '--link1--' in route.lower():
            raise ValueError("Use one route beginning with # per stage")
        if phase != 'opt' and not re.search(r'geom\s*=\s*\(?allcheck\b', route, re.I):
            raise ValueError("Single-point templates need geom=allcheck")
        settings = ([] if phase == 'opt' else ['%oldchk=opt.chk'])
        settings += ['%chk=' + phase + '.chk', f"%mem={info['mem_gb']}GB",
                     f"%nprocshared={info['nprocshared']}", route, '']
        if phase == "opt":
            settings.extend([title, '', f"{Chem.GetFormalCharge(mol)} 1"])
            for a, (x, y, z) in zip(mol.GetAtoms(), mol.GetConformer().GetPositions()):
                if a.GetIsotope():
                    raise ValueError("Isotopic Gaussian input needs an explicit isotope protocol")
                settings.append(f"{a.GetSymbol():<3} {x:16.9f} {y:16.9f} {z:16.9f}")
            settings.append('')
        result[phase] = '\n'.join(settings) + '\n'
    return result


def binary(value, names):
    for candidate in ([str(value)] if value else names):
        path = shutil.which(candidate)
        if path:
            return Path(path).resolve()
    raise FileNotFoundError(f"Executable unavailable: {value or names}")


def run_job(directory, phase, gaussian=None, formchk=None):
    from gaussian_read import check_phase, terminated
    wd = Path(directory).resolve()
    exe = binary(gaussian or os.getenv("GAUSSIAN_EXE"), ['g16', 'g09'])
    local_formchk = exe.with_name('formchk' + exe.suffix)
    form = binary(formchk or (local_formchk if local_formchk.exists() else None), ['formchk'])
    env = os.environ.copy()
    if os.name == 'nt':
        env['GAUSS_EXEDIR'] = str(exe.parent)
        env['PATH'] = str(exe.parent) + os.pathsep + env['PATH']
    env['GAUSS_SCRDIR'] = str(wd)
    src = wd / (phase + '.gjf')
    log = wd / (phase + '.log')
    chk = wd / (phase + '.chk')
    fchk = wd / (phase + '.fchk')
    if any(x.exists() for x in (log, chk, fchk)):
        raise FileExistsError(f"Existing {phase} results. Use a new job directory.")
    if phase != 'opt' and not (wd / 'opt.chk').is_file():
        raise ValueError("Run opt first or supply the matching opt.chk")
    text = src.read_text(encoding='utf-8-sig')
    route = re.search(r'(?ms)^ *#.*?(?=\n[ \t]*\n)', text)
    if not route:
        raise ValueError("Missing route section")
    check_phase(route[0],phase)
    if phase!='opt' and not re.search(r'geom\s*=\s*\(?allcheck\b',route[0],re.I):
        raise ValueError("Expected geom=allcheck for the single point")
    settings = re.findall(r'(?mi)^%(oldchk|chk)\s*=\s*(\S+)', text)
    target = ([] if phase == 'opt' else [('oldchk','opt.chk')]) + [('chk',chk.name)]
    if [(k.lower(), v) for k,v in settings] != target or '--link1--' in text.lower():
        raise ValueError("Keep the generated CHK names and single job layout")
    for flag in ('mem', 'nprocshared'):
        value = re.search(r'(?mi)^%' + flag + r'\s*=\s*(\S+)', text)
        if not value:
            raise ValueError("Specify %" + flag)
        print(phase, flag, value[1], flush=True)
    if os.name == "nt":
        r = subprocess.run([str(exe), src.name, log.name], cwd=wd, env=env,
                           stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if r.stdout:
            (wd / (phase + '.console.txt')).write_bytes(r.stdout)
    else:
        with src.open('rb') as inp, log.open('xb') as output:
            r = subprocess.run([str(exe)], cwd=wd, env=env, stdin=inp, stdout=output, stderr=subprocess.STDOUT)
    output = log.read_text(errors='replace') if log.is_file() else ''
    if r.returncode or not terminated(output) or not chk.is_file():
        raise RuntimeError(f"Gaussian {phase} did not finish: {output[-440:]}")
    r = subprocess.run([str(form), chk.name, fchk.name], cwd=wd, env=env,
                       stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if r.returncode or not fchk.is_file() or not fchk.stat().st_size:
        raise RuntimeError("formchk failed: " + r.stdout.decode(errors="replace")[-300:])
    print(phase, 'normal termination', fchk.stat().st_size, 'bytes', flush=True)

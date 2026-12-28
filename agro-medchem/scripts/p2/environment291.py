"""Read-only P2.9.1 inventory. Standalone Python 3.8+, including via WSL stdin."""
import importlib.metadata as metadata
import importlib.util
import json
import os
import platform
import re
import shutil
import subprocess
import sys
from pathlib import Path


def platform_kind(system, release, environ):
    if system == 'Linux' and ('microsoft' in release.lower() or 'WSL_DISTRO_NAME' in environ):
        return 'wsl'
    return {'Windows': 'windows', 'Linux': 'linux'}.get(system, 'other')


def decode(raw):
    if b'\x00' in raw[:128] or raw.startswith(b'\xff\xfe'):
        return raw.decode('utf-16-le', errors='replace').lstrip('\ufeff')
    return raw.decode('utf-8-sig', errors='replace')


def run(cmd, stdin=b'', timeout=15):
    try:
        r = subprocess.run(cmd, input=stdin, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                           timeout=timeout, shell=False, env=dict(os.environ, WSL_UTF8='1'))
        return r.returncode, decode(r.stdout).strip(), decode(r.stderr).strip()
    except (OSError, subprocess.TimeoutExpired) as exc:
        return -1, '', str(exc)


def package(key):
    try:
        return metadata.version(key)
    except (metadata.PackageNotFoundError, ValueError, OSError):
        return None


def executable(names, kind):
    for name in names:
        path = shutil.which(name)
        if path and (kind == 'windows' or not path.lower().endswith(('.exe', '.bat', '.cmd'))):
            return str(Path(path).absolute())
    return None


def memory():
    try:
        if os.name == 'nt':
            import ctypes
            data = (ctypes.c_ulonglong * 8)()
            data[0] = ctypes.sizeof(data)
            if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(data)):
                return int(data[2])
        else:
            for line in Path('/proc/meminfo').read_text('ascii').splitlines():
                if line.startswith('MemAvailable:'):
                    return int(line.split()[1]) * 1024
    except (OSError, ValueError, AttributeError):
        pass
    return None


def inventory():
    kind = platform_kind(platform.system(), platform.release(), os.environ)
    commands = dict(gmx=('gmx', 'gmx_mpi'), gmx_MMPBSA=('gmx_MMPBSA',), cpptraj=('cpptraj',),
                    sander=('sander',), pbsa=('pbsa',), mpirun=('mpirun', 'mpiexec'))
    paths = {k: executable(v, kind) for k, v in commands.items()}
    packages = {k: package(k) for k in ('numpy', 'scipy', 'rdkit', 'ParmEd', 'gmx_MMPBSA', 'mpi4py')}
    # Conda and older RDKit installations need not have dist-info.
    available = {k: importlib.util.find_spec(k) is not None for k in
                 ('numpy', 'scipy', 'rdkit', 'parmed', 'GMXMMPBSA')}
    version = None
    if paths['gmx']:
        rc, out, err = run([paths['gmx'], '--version'])
        match = re.search(r'GROMACS version:\s*([^\r\n]+)', out + '\n' + err, re.I)
        if not rc and match:
            version = match.group(1).strip()
    missing = [k for k in ('gmx', 'gmx_MMPBSA', 'sander', 'cpptraj') if not paths[k]]
    missing += [k for k in ('parmed', 'GMXMMPBSA') if not available[k]]
    warnings = []
    if kind not in ('linux', 'wsl'):
        warnings.append('USE_LINUX_OR_WSL_BACKEND')
    if sys.version_info[:2] not in ((3, 11), (3, 12)):
        warnings.append('PYTHON_OUTSIDE_1.7.1_BASELINE')
    if packages['gmx_MMPBSA'] != '1.7.1':
        warnings.append('GMX_MMPBSA_1.7.1_UNCONFIRMED')
    if not version or not re.match(r'^202[2-6]\b', version):
        warnings.append('GROMACS_2022_TO_2026_UNCONFIRMED')
    amber = None
    try:
        records = list((Path(sys.prefix)/'conda-meta').glob('ambertools-*.json'))
        if len(records) == 1:
            amber = json.loads(records[0].read_text('utf8'))['version']
    except (KeyError, ValueError, OSError):
        pass
    if not amber or not re.match(r'^(24\.(?:[89]|[1-9]\d+)|25|26)\b', amber):
        warnings.append('AMBERTOOLS_24.8_TO_26_UNCONFIRMED')
    return dict(platform=kind, architecture=platform.machine(), release=platform.release(),
                distro=os.environ.get('WSL_DISTRO_NAME'), python=sys.executable,
                python_version=platform.python_version(), executable_paths=paths, packages=packages,
                modules=available, cpu_count=os.cpu_count(), available_memory_bytes=memory(),
                free_bytes_cwd=shutil.disk_usage('.').free, gromacs_version=version, ambertools_conda=amber,
                preview_missing=[k for k in ('numpy', 'scipy', 'rdkit') if not available[k]],
                backend_missing=missing, warnings=warnings, runtime_verified=False)


def inspect_wsl(distro=None, linux_python='/usr/bin/python3'):
    wsl = shutil.which('wsl.exe')
    if not wsl:
        return dict(status='WSL_COMMAND_MISSING', distributions=[])
    rc, ver, _ = run([wsl, '--version'])
    result = dict(version=ver.splitlines()[0] if not rc and ver else None, distributions=[])
    rc, out, err = run([wsl, '--list', '--quiet'])
    if rc:
        result.update(status='WSL_LIST_FAILED', diagnostic=(out or err)[:500])
        return result
    names = [s.strip() for s in out.splitlines() if s.strip()]
    result.update(distributions=names, status='NOT_PROBED' if names else 'NO_DISTRO')
    if names:
        rc, listing, _ = run([wsl, '--list', '--verbose'])
        if not rc:
            result['generations'] = {}
            for name in names:
                match = re.search(r'^[ *]*' + re.escape(name) + r'\s+.+?\s+([12])\s*$',
                                  listing, re.MULTILINE)
                if match:
                    result['generations'][name] = int(match.group(1))
    if not distro:
        return result
    if distro not in names:
        raise ValueError('Select an installed distribution by exact name')
    if not linux_python.startswith('/') or any(c in linux_python for c in '\r\n\0'):
        raise ValueError('Use an absolute Linux Python path')
    # No shell interpolation, no copied script in a writable startup directory.
    cmd = [wsl, '--distribution', distro, '--cd', '~', '--exec', linux_python, '-B', '-X', 'utf8', '-']
    rc, out, err = run(cmd, Path(__file__).read_bytes(), 35)
    try:
        probe = json.loads(out)
        if rc or probe.get('platform') != 'wsl' or probe.get('distro') != distro:
            raise ValueError('WSL identity mismatch')
        result.update(status='INSPECTED', selected=distro, inventory=probe)
    except (ValueError, AttributeError):
        result.update(status='PROBE_FAILED', diagnostic=(err or out)[:500])
    return result


def doctor(distro=None, linux_python=None):
    local = inventory()
    if (distro or linux_python) and local['platform'] != 'windows':
        raise ValueError('On Linux or WSL run doctor directly without --distro')
    if linux_python and not distro:
        raise ValueError('--linux-python requires --distro')
    report = dict(schema='agro-291-environment-1', local=local, permit_execution=False,
                  route='OFFLINE_TRANSFER' if local['platform'] == 'windows' else 'LOCAL_INSPECTION')
    if local['platform'] == 'windows':
        report['wsl'] = inspect_wsl(distro, linux_python or '/usr/bin/python3')
        if report['wsl']['status'] == 'INSPECTED':
            report['route'] = 'WSL_INSPECTION'
    return report


if __name__ == '__main__':
    if __file__ == '<stdin>' and sys.platform.startswith('linux'):
        # wsl --exec skips activation. Prefer the requested environment's bin directory here only.
        os.environ['PATH'] = str(Path(sys.executable).parent) + os.pathsep + os.environ.get('PATH', '')
    print(json.dumps(inventory(), ensure_ascii=True))

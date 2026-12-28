"""Local, single-conformer GFN2-xTB descriptors for the optional deep SAR view."""
from functools import lru_cache
from hashlib import sha256
import importlib.util
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
from types import SimpleNamespace

from rdkit import Chem, rdBase


SEED = 17123


def _check(condition, why):
    if not condition:
        raise ValueError(why)


def locate(executable=None):
    """Prefer an explicit binary. Do not run a program found implicitly in the project."""
    name = 'xtb.exe' if os.name == 'nt' else 'xtb'
    explicit = executable or os.environ.get('XTB_EXE')
    if explicit:
        candidates = [Path(explicit).expanduser()]
    else:
        candidates = []
        home = os.environ.get('XTBHOME')
        if home:
            candidates.append(Path(home) / 'bin' / name)
        for entry in os.environ.get('PATH', '').split(os.pathsep):
            path = Path(entry.strip('"'))
            if path.is_absolute() and path.resolve() != Path.cwd().resolve():
                candidates.append(path / name)
        root = Path(sys.prefix)
        candidates.extend([root / 'bin' / name, root / 'Library' / 'bin' / name])
        if os.name == 'nt':
            # A standalone Windows xTB distribution next to the Python installation.
            candidates.extend(sorted((root.parent / 'DFT').glob('xtb-*/bin/xtb.exe'), reverse=True))
    for p in candidates:
        if p.is_file() and os.access(str(p), os.X_OK) and (os.name != 'nt' or p.suffix.lower() == '.exe'):
            return p.resolve()
    raise ValueError('找不到 xTB 可执行文件，请指定程序路径或设置 XTB_EXE。')


@lru_cache(maxsize=1)
def _p0():
    # Use the skill's verified force-field and atom-order checks. sar/chemistry.py is distinct.
    path = Path(__file__).resolve().parents[1] / 'chemistry.py'
    spec = importlib.util.spec_from_file_location('_agro_p0_chemistry', str(path))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _prepare(smiles):
    _check(isinstance(smiles, str) and smiles and not re.search(r'\s|\|', smiles),
           '仅接受一个不含名称或注释的 SMILES。')
    p0 = _p0()
    rec = SimpleNamespace(kind='smi', name='input', data=smiles, error='')
    mol = p0.read_structure(rec, None, {'warnings': []})
    _check(all(a.GetSymbol() in ('H', 'B', 'C', 'N', 'O', 'F', 'Si', 'P', 'S', 'Cl', 'Br', 'I')
               for a in mol.GetAtoms()), '简单 xTB 分析仅支持常见有机元素，其他体系需单独核对自旋及参数。')
    _check(all(s.specified == Chem.StereoSpecified.Specified for s in Chem.FindPotentialStereo(mol)),
           '请先确定立体化学，不能随机选用一个异构体做 xTB。')
    prep = dict(input=smiles, seed=SEED, rdkit=rdBase.rdkitVersion)
    mol = p0.optimize(rec, None, dict(forcefield='auto', seed=SEED, max_iters=2000), prep)
    _check(not prep['review_reasons'] and prep['smiles'] == prep['input_smiles'],
           '三维预处理后的分子身份或立体化学待复核。')
    electrons = sum(a.GetAtomicNum() for a in mol.GetAtoms()) - prep['charge']
    _check(electrons % 2 == 0, '仅支持无自由基的偶电子闭壳层模型。')
    return prep, Chem.MolToXYZBlock(mol, precision=10).encode('ascii')


def _parse(raw, log, atom_count, charge):
    """Cross-check xTB's --json file against the independently printed summary."""
    _check(re.search(r'(?im)^\s*normal termination of xtb\s*$', log) and
           re.search(r'convergence criteria satisfied', log, re.I) and
           not re.search(r'(?:failed to converge|not converged|abnormal termination|'
                         r'convergence criteria not satisfied|fatal error|\[ERROR\])', log, re.I),
           'xTB 未正常结束或未确认自洽收敛，请检查 xtb.log。')
    try:
        d = json.loads(raw)
        _check(d['method'] == 'GFN2-xTB' and d['xtb version'] and d['xtb version'] in log,
               'xTB 方法或版本与日志不符。')
        n = d['number of electrons']
        _check(type(n) is int and n > 0 and n % 2 == 0 and d['number of unpaired electrons'] == 0,
               'xTB 电子态不符合闭壳层假设。')
        i = n // 2
        energies, occ = d['orbital energies / eV'], d['fractional occupation']
        q, mu = d['partial charges'], d['dipole / a.u.']
        gap = d['HOMO-LUMO gap / eV']
        _check(all(math.isfinite(x) for x in energies + occ + q + mu + [gap, d['total energy']]),
               'xTB 输出出现非有限数据。')
        _check(len(q) == atom_count and abs(math.fsum(q) - charge) < 1e-4 and len(mu) == 3,
               'xTB 逐原子电荷、总电荷或偶极数据不符。')
        _check(len(energies) == len(occ) == d['number of molecular orbitals'] and i < len(occ)
               and all(abs(x - (2 if j < i else 0)) < 1e-4 for j, x in enumerate(occ)),
               '轨道数不符或存在明显的分数占据，请复核电子态。')
        homo, lumo = energies[i-1], energies[i]
        _check(gap >= 0 and abs(lumo - homo - gap) < 1e-5, 'xTB 能隙和轨道能不一致。')
        for level, value in (('HOMO', homo), ('LUMO', lumo)):
            printed = re.findall(r'([+\-0-9.Ee]+)\s+\(' + level + r'\)', log)
            _check(printed and abs(float(printed[-1]) - value) < 1e-4,
                   'xTB 日志的前线轨道能与 JSON 不符。')
        dipole = math.sqrt(math.fsum(x*x for x in mu)) * 2.541746473
        summary = re.search(r'HOMO-LUMO GAP\s+([-\d.E+]+)\s+eV', log, re.I)
        header = re.search(r'molecular dipole:\s*.*?tot \(Debye\).*?\bfull:\s*([^\r\n]+)', log, re.I | re.S)
        _check(summary and header and abs(float(summary.group(1)) - gap) < 1e-5 and
               abs(float(header.group(1).split()[-1]) - dipole) < .001,
               'xTB 日志的能隙或偶极矩与 JSON 不符。')
        return dict(method=d['method'], version=d['xtb version'], charge=charge, uhf=0,
                    homo_eV=homo, lumo_eV=lumo, gap_eV=gap, dipole_D=round(dipole, 6))
    except (KeyError, TypeError, IndexError, OverflowError, json.JSONDecodeError) as e:
        raise ValueError('xTB JSON 缺失字段或输出格式不兼容。') from e


def _save(path, obj):
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False) + '\n', encoding='utf-8')


def calculate(smiles, folder, executable=None):
    """Run only for the requested deep level, without reusing any prior molecule's files."""
    exe = locate(executable)
    folder = Path(folder)
    prep, xyz = _prepare(smiles)
    args = [exe.as_posix(), 'input.xyz', '--gfn', '2', '--sp', '--json', '--norestart',
            '--chrg', str(prep['charge']), '--uhf', '0', '--parallel', '1', '--strict']
    env = dict(os.environ, OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    folder.mkdir(parents=True, exist_ok=False)
    (folder / 'input.xyz').write_bytes(xyz)
    prep.update(command=args, xyz_sha256=sha256(xyz).hexdigest(), phase='gas', task='single-point',
                spin_assumption='closed-shell singlet')
    _save(folder / 'preparation.json', prep)
    try:
        with (folder / 'xtb.log').open('wb') as log:
            run = subprocess.run(args, cwd=folder, env=env, stdin=subprocess.DEVNULL, stdout=log,
                                 stderr=subprocess.STDOUT, timeout=300, shell=False)
    except subprocess.TimeoutExpired as e:
        raise RuntimeError('xTB 单点超时（300 秒），请检查 xtb.log。') from e
    except OSError as e:
        raise RuntimeError('xTB 启动失败，请检查可执行文件及依赖。') from e
    _check(run.returncode == 0 and (folder / 'xtbout.json').is_file(),
           'xTB 失败或未写出 xtbout.json，请检查 xtb.log。')
    _check((folder / 'input.xyz').read_bytes() == xyz, 'xTB 输入坐标发生改变。')
    raw, log = (folder / 'xtbout.json').read_bytes(), (folder / 'xtb.log').read_bytes()
    data = _parse(raw, log.decode('utf8', 'replace'), prep['atoms'], prep['charge'])
    data.update(smiles=prep['smiles'], forcefield=prep['forcefield'], seed=SEED, phase='gas',
                xyz_sha256=prep['xyz_sha256'], log_sha256=sha256(log).hexdigest(),
                output_sha256=sha256(raw).hexdigest())
    _save(folder / 'result.json', data)
    return data

"""Check local dependencies. Installation is opt-in and scoped to a separate runtime."""
import argparse
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys

SCRIPTS = Path(__file__).resolve().parents[1]
DEFAULT = Path.home() / '.agro-medchem' / 'runtime'
CORE = {'PyQt5.QtWidgets': 'PyQt5>=5.15,<6',
        'nacl.bindings.crypto_secretstream': 'PyNaCl>=1.5,<2',
        'psutil': 'psutil>=5.9', 'openpyxl': 'openpyxl>=3.1,<4'}
CHEM = {'rdkit.Chem.Draw.rdMolDraw2D': 'rdkit>=2023.9', 'numpy': 'numpy>=1.23'}
ANALYSIS = {'scipy': 'scipy>=1.9', 'matplotlib': 'matplotlib>=3.6',
            'reportlab': 'reportlab>=3.6', 'yaml': 'PyYAML>=6'}
JS = ('exceljs@4.4.0', 'jszip@3.10.1', '@napi-rs/canvas@1.2.1')
PROBE = """
import importlib, importlib.metadata, json, sys
data = {}
for module, package in json.loads(sys.argv[1]).items():
    name = package.split('>')[0]
    try:
        importlib.import_module(module)
        try:
            version=importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            # Conda and distro packages need not provide PyPI metadata.
            if name=='PyQt5':
                version=importlib.import_module('PyQt5.QtCore').PYQT_VERSION_STR
            else:
                package_root=importlib.import_module(module.split('.')[0])
                version=getattr(package_root,'__version__','可导入')
        data[name] = {'ok': True, 'version': version}
    except Exception as e:
        data[name] = {'ok': False, 'reason': str(e)[:250]}
print(json.dumps(data))
"""
NODE_PROBE = """
import {pathToFileURL} from 'node:url';
const url=pathToFileURL(process.argv[1]);
const {dependency}=await import(url.href);
const status={node:process.versions.node};
try{
  const {backend,Workbook}=await import(new URL('./assay.mjs',url));
  Workbook.create();
  if(backend==='portable')dependency('jszip');
  status.xlsx=backend;
}catch(e){status.excel_error=e.message.slice(0,320);}
try{
  const {GlobalFonts,createCanvas}=dependency('@napi-rs/canvas');
  createCanvas(2,2).toBuffer('image/png');
  status.canvas=true;
  for(const key of ['ARIAL_REGULAR','ARIAL_BOLD']){
    if(process.env[key]&&!GlobalFonts.registerFromPath(process.env[key],'Arial'))throw Error(key+' 路径无效');
  }
  status.arial=GlobalFonts.has('Arial');
}catch(e){status.plot_error=e.message.slice(0,320);}
console.log(JSON.stringify(status));
"""


def is_wsl():
    return platform.system() == 'Linux' and ('microsoft' in platform.release().lower()
            or bool(os.environ.get('WSL_DISTRO_NAME')))


def venv_python(root, windows=None):
    if windows is None:
        windows = os.name == 'nt'
    return root / 'venv' / ('Scripts/python.exe' if windows else 'bin/python')


def system_node(root):
    configured = os.environ.get('SAR_NODE')
    if configured:
        return shutil.which(configured)
    # Keep the existing runtime as a fallback for a pre-migration installation.
    binary = 'node.exe' if os.name == 'nt' else 'node'
    bundled = Path.home()/'.cache'/'codex-runtimes'/'codex-primary-runtime'/'dependencies'/'node'/'bin'/binary
    system = shutil.which(binary)
    if (os.getenv('ASSAY_BACKEND')=='portable' or os.getenv('ASSAY_MODULES') or
            (root/'node_modules'/'exceljs').is_dir() or not bundled.is_file()):
        return system or (str(bundled) if bundled.is_file() else None)
    return str(bundled)


def chosen_env(root, node):
    env = os.environ.copy()
    env.pop('PYTHONPATH', None)
    env.pop('PYTHONHOME', None)
    env.pop('NODE_OPTIONS', None)
    env['PYTHONUTF8'] = '1'
    if node:
        env['SAR_NODE'] = node
    modules = root/'node_modules'
    if modules.is_dir():
        env.setdefault('ASSAY_MODULES', str(modules))
        if (modules/'exceljs').is_dir():
            env.setdefault('ASSAY_BACKEND', 'portable')
    return env


def required(opts):
    pkgs = CORE.copy()
    if opts.rdkit or opts.analysis:
        pkgs.update(CHEM)
    if opts.analysis:
        pkgs.update(ANALYSIS)
    return pkgs


def probe_json(cmd, env):
    try:
        p = subprocess.run(cmd, env=env, stdin=subprocess.DEVNULL, capture_output=True,
                           cwd=str(SCRIPTS), timeout=60)
        if p.returncode == 0:
            return json.loads(p.stdout.decode('utf-8').strip().splitlines()[-1])
        return {'error': p.stderr.decode('utf-8','replace')[-650:] or str(p.returncode)}
    except (OSError, subprocess.TimeoutExpired, ValueError, IndexError) as exc:
        return {'error': str(exc)}


def check(root, opts):
    python = venv_python(root)
    if not python.is_file():
        python = Path(sys.executable)
    node = system_node(root)
    env = chosen_env(root, node)
    packages = probe_json([str(python), '-B', '-X', 'utf8', '-c', PROBE,
                           json.dumps(required(opts))], env)
    js = probe_json([node, '--input-type=module', '-e', NODE_PROBE,
                     str(SCRIPTS/'assays'/'runtime.mjs')], env) if node else {'error': '未找到 Node.js'}
    display = platform.system() != 'Linux' or bool(env.get('DISPLAY') or env.get('WAYLAND_DISPLAY'))
    gui = all(isinstance(packages.get(k),dict) and packages[k]['ok']
              for k in ('PyQt5','PyNaCl','psutil')) and display
    js_ok = bool(js.get('xlsx') and js.get('canvas') and js.get('arial') and not js.get('plot_error'))
    ok = all(isinstance(v,dict) and v['ok'] for v in packages.values()) and (opts.python_only or js_ok)
    return dict(system='WSL' if is_wsl() else platform.system(), root=str(root),
                python=str(python), packages=packages, node=node, javascript=js,
                desktop=gui, display=display, checks_passed=ok,
                programs={name:shutil.which(name) for name in
                          ('obabel','xtb','vina','gmx','Multiwfn','vmd','pymol')})


def install(root, opts):
    npm = shutil.which('npm.cmd' if os.name == 'nt' else 'npm')
    if not opts.python_only and not (npm and shutil.which('node')):
        raise ValueError('请先安装系统 Node.js 和 npm，或使用 --python-only 仅安装 Python 依赖。')
    if root == Path.home() or root.parent == root:
        raise ValueError('请指定独立运行环境子目录。')
    if root.is_dir() and not (root/'.agro-runtime').is_file():
        names = {p.name for p in root.iterdir()}
        if names - {'package.json','package-lock.json','node_modules'}:
            raise ValueError('该目录已有其他文件，请使用空目录作为独立运行环境。')
    root.mkdir(parents=True,exist_ok=True,mode=0o700)
    for target in ('venv','node_modules','package.json','package-lock.json','.agro-runtime'):
        path=root/target
        if path.is_symlink() or getattr(path,'is_junction',lambda:False)():
            raise ValueError('运行环境不应包含外部链接 '+target)
    (root/'.agro-runtime').touch()
    env=chosen_env(root,system_node(root))
    def run(cmd):
        subprocess.run(cmd, env=env, cwd=str(root), check=True, stdout=sys.stderr)
    py = venv_python(root)
    if not py.is_file():
        run([sys.executable,'-B','-m','venv','venv'])
    if not (root/'venv'/'pyvenv.cfg').is_file():
        raise ValueError('运行环境不是独立的 Python venv。')
    if opts.uv:
        uv=shutil.which('uv')
        if not uv:
            raise ValueError('未找到 uv。省略 --uv 将使用 venv 自带的 pip。')
        env.setdefault('UV_HTTP_TIMEOUT','120')
        run([uv,'--no-config','pip','install','--python',str(py),'--only-binary',':all:',
             *required(opts).values()])
    else:
        run([str(py),'-B','-m','pip','--isolated','install','--disable-pip-version-check',
             '--timeout','120','--only-binary=:all:',*required(opts).values()])
    if not opts.python_only:
        run([npm,'install','--prefix','.','--no-audit','--no-fund',
             '--ignore-scripts','--save-exact',*JS])


def report(data):
    print('系统',data['system'],'    运行目录',data['root'])
    print('Python',data['python'])
    for name,p in data['packages'].items():
        print(' ',name,p.get('version') or p.get('reason') if isinstance(p,dict) else p)
    print('Node.js',data['node'] or '未找到')
    for key,value in data['javascript'].items():
        print(' ',key,value)
    if not data['display']:
        print('未检测到图形会话。可使用命令行，桌面端需要图形环境。')
    if not data['javascript'].get('arial'):
        print('绘图需要已授权的 Arial 字体，见 references/portable-analyses.md。')
    if not data['checks_passed']:
        print('仍有未满足的依赖。请检查列表，按需添加 --install。')
    else:
        print('依赖检查通过。')


def main(argv=None):
    parser=argparse.ArgumentParser(description='默认只检测本地依赖。安装仅在指定 --install 后执行。')
    parser.add_argument('--prefix',type=Path,default=DEFAULT,help='独立运行目录')
    parser.add_argument('--install',action='store_true',help='仅在独立运行目录安装依赖')
    parser.add_argument('--uv',action='store_true',help='用本机已有的 uv 安装 Python 包')
    parser.add_argument('--rdkit',action='store_true',help='附加 RDKit 与 NumPy')
    parser.add_argument('--analysis',action='store_true',help='附加 RDKit、科学分析及报告依赖')
    parser.add_argument('--python-only',action='store_true',help='不安装 npm 模块，不要求 Node/字体检查通过')
    parser.add_argument('--json',action='store_true',help='输出 JSON')
    parser.add_argument('--launch',action='store_true',help='在检测到的 Python 环境启动桌面')
    parser.add_argument('--home',type=Path,help='传给桌面的工作库路径')
    opts=parser.parse_args(argv)
    if opts.json and opts.launch:
        parser.error('--json 仅用于检测和安装')
    if opts.home and not opts.launch:
        parser.error('--home 仅和 --launch 配合使用')
    root=opts.prefix.expanduser().resolve()
    try:
        if opts.install:
            install(root,opts)
        data=check(root,opts)
        if opts.json:
            print(json.dumps(data,ensure_ascii=False),flush=True)
        else:
            report(data)
        if opts.launch:
            if not data['desktop']:
                raise ValueError('缺少桌面依赖或图形会话，请检查上方结果。')
            cmd=[data['python'],'-B','-X','utf8',str(SCRIPTS/'lab'/'desktop.py')]
            if opts.home:
                cmd.extend(['--home',str(opts.home.expanduser().resolve())])
            return subprocess.call(cmd,env=chosen_env(root,data['node']))
        return 0 if data['checks_passed'] else 1
    except (OSError,subprocess.CalledProcessError,ValueError) as exc:
        if opts.json:
            print(json.dumps({'error':str(exc)},ensure_ascii=False))
        else:
            print('运行失败',exc,file=sys.stderr)
        return 2


if __name__ == '__main__':
    sys.exit(main())

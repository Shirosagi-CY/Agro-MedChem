"""Verified continuation from one neutral Gaussian job to RESP2, ESP and Fukui analysis."""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import jobs
from gaussian_io import binary, resources
from gaussian_read import terminated
from mw import Engine, read, require, save, sha

SCRIPTS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SCRIPTS / 'p2'))
sys.path.insert(0, str(SCRIPTS / 'p153'))
import resp_source
from fd_states import state, frame

PHASES = ('opt', 'gas', 'water')
IONS = ('N+1', 'N-1')


def cli():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('action', choices=['check', 'charges', 'prepare-ions', 'ions', 'esp',
                                      'fields', 'fd', 'all', 'verify'])
    p.add_argument('--job', type=Path, default=Path('live-pose/qm'))
    p.add_argument('--out', type=Path, default=Path('live-dft'))
    p.add_argument('--profile', choices=('pyd', 'general'), default='pyd')
    src = p.add_mutually_exclusive_group()
    src.add_argument('--gaussian-root', type=Path, default=Path('live-gaussian'))
    src.add_argument('--results', type=Path, help='External folder containing phase-named LOG and FCHK files')
    p.add_argument('--threads', type=int, default=4, help='Multiwfn threads')
    p.add_argument('--multiwfn')
    p.add_argument('--settings', type=Path)
    p.add_argument('--grid', choices=['low', 'medium', 'high'], default='medium')
    p.add_argument('--fd-spacing', type=float, help='Common finite-difference grid spacing in bohr')
    p.add_argument('--unit', choices=('kcal/mol', 'eV', 'a.u.'), default='kcal/mol')
    p.add_argument('--vmd', help='Also render with this VMD executable')
    p.add_argument('--execute', action='store_true', help='Allow two additional vertical ion single points')
    p.add_argument('--gaussian')
    p.add_argument('--formchk')
    p.add_argument('--qc-ion',action='append',choices=IONS,default=[],
                   help='Use quadratic SCF for this ion only. Retain this option for subsequent re-entry.')
    p.add_argument('--scratch', type=Path)
    p.add_argument('--mem', type=int, help='Ion memory in GB, by default use gas.gjf')
    p.add_argument('--cores', type=int, help='Ion core count, by default use gas.gjf')
    for name in ('plus', 'minus'):
        p.add_argument('--' + name, nargs=2, type=Path, metavar=('LOG', 'FCHK'))
    return p


def digest(path):
    result = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(2**20), b''):
            result.update(block)
    return result.hexdigest()


def products(folder):
    return {f.relative_to(folder).as_posix(): digest(f)
            for f in sorted(folder.rglob('*')) if f.is_file()}


def publish(path, obj):
    if path.is_file():
        require(read(path) == obj, 'Changed evidence for ' + str(path))
        return
    with tempfile.TemporaryDirectory(dir=str(path.parent)) as td:
        staged = Path(td) / path.name
        save(staged, obj)
        staged.replace(path)


def validate_pair(job, rows, report):
    """Additional invariants for the original numbered R/S-Pyd pair, never a remapping rule."""
    require(job.get('origin') == 'confirmed_pose' and job['reference'] == 'R-Pyd'
            and report['atom_count'] == 42 and report['hydrogens'] == 16
            and [(r['name'], r['cip']) for r in report['members']] ==
            [('R-Pyd', {'13': 'R'}), ('S-Pyd', {'13': 'S'})],
            'Expected confirmed enantiomeric Pyd poses with C13 and all 16 H atoms')
    require(all(str(r['source_engine']).lower() == 'vina' for r in report['members']),
            'Only confirmed Vina poses are eligible for this run')
    require({'parent': 9, 'hydrogens': [28, 29], 'anchors': [5, 13]} in report['sites'],
            'Unexpected C9 environment')
    for name, expected in [('R-Pyd', [28, 29]), ('S-Pyd', [29, 28])]:
        pair = [r for r in rows if r['molecule'] == name and r['member_row'] in (28, 29)]
        require([r['reference_row'] for r in pair] == expected and
                all(r['element'] == 'H' and r['parent_row'] == r['reference_parent'] == 9
                    for r in pair), 'Check H28/H29 and parent C9 on ' + name)


def neutral_files(args, report):
    files = {}
    parent = None
    for phase in PHASES:
        if args.results:
            files[phase] = sorted(f for f in args.results.iterdir() if f.is_file()
                                  and f.stem.lower() == phase and f.suffix.lower() in jobs.LOG + jobs.WAVE)
            require(len(files[phase]) == 2 and sum(f.suffix.lower() in jobs.WAVE
                    for f in files[phase]) == 1, 'Need exactly one log and wavefunction for ' + phase)
            continue
        identity = dict(job_sha256=report['job_sha256'], gjf=report['stages'][phase]['sha256'], parent=parent)
        matches = [f for f in (args.gaussian_root / 'gaussian').glob(phase + '-*/complete.json')
                   if read(f)['identity'] == identity]
        require(len(matches) == 1, 'Need one verified Gaussian attempt for ' + phase)
        folder = matches[0].parent
        result = read(matches[0])['files']
        require(set(result) == {phase + ext for ext in ('.gjf', '.chk', '.log', '.fchk')}
                and result[phase + '.gjf'] == identity['gjf']
                and all(digest(folder / key) == val for key, val in result.items()),
                'Changed cached neutral inputs or results for ' + phase)
        if phase == 'opt':
            parent = result['opt.chk']
        files[phase] = [folder / (phase + ext) for ext in ('.log', '.fchk')]
    return files


def run_stage(root, name, recipe, produce):
    """A stage is reusable only when its inputs and output content match a successful run."""
    folder = root / name
    stamp = root / (name + '.done.json')
    if stamp.is_file():
        meta = read(stamp)
        require(meta['recipe'] == recipe and meta['files'] == products(folder) and meta['files'],
                'Stage inputs or artifacts changed, inspect ' + str(stamp))
        print('Verified existing', name, flush=True)
    else:
        require(not folder.exists(), 'Incomplete stage, preserve or move its folder before retry: ' + str(folder))
        print('Starting', name, flush=True)
        produce(folder)
        files = products(folder)
        require(files, 'Empty stage ' + name)
        publish(stamp, dict(recipe=recipe, files=files))
        print('Finished', name, flush=True)
    return folder


def command(script, *args):
    return [sys.executable, '-B', '-X', 'utf8', '-u', str(SCRIPTS / script), *map(str, args)]


def ion_input(prep, folder, key, task, qc=False):
    """Never edit the prepared reference input. An optional SCF solver is the only change."""
    src = folder / (key + '.gjf')
    original = prep / src.name
    require(sha(original) == task['sha256'] and task['file']==src.name, 'Ion GJF changed')
    if not qc:
        shutil.copyfile(original,src)
        require(sha(src)==task['sha256'],'Ion GJF copy changed')
        return src,task
    raw=original.read_bytes()
    route=task['route']
    new=route+' scf=(qc,maxcycle=256)'
    require(raw.count(route.encode('ascii'))==1 and 'scf=' not in route.lower(),
            'Cannot safely replace ion route')
    with src.open('xb') as f:
        f.write(raw.replace(route.encode('ascii'),new.encode('ascii'),1))
    require(src.read_bytes().replace(new.encode('ascii'),route.encode('ascii'),1)==raw,
            'Changed geometry or settings in quadratic SCF retry')
    return src,dict(task,route=new,sha256=sha(src),prepared_sha256=task['sha256'])


def gaussian_ion(args, folder, key, prep):
    """Independent fixed-geometry jobs. Neither ion uses the neutral's geometry checkpoint."""
    meta = read(prep / 'prepared.json')
    require(args.execute and key in IONS and meta['phase'] == 'gas', 'Ion execution requires --execute')
    ram = meta['resources']
    require(resources()['free_at_generation_GiB'] >= ram['mem_gb'], 'Insufficient available memory for ion')
    exe = binary(args.gaussian or os.getenv('GAUSSIAN_EXE'), ['g16', 'g09'])
    sibling = exe.with_name('formchk' + exe.suffix)
    form = binary(args.formchk or (sibling if sibling.is_file() else None), ['formchk'])
    if args.scratch:
        args.scratch.mkdir(parents=True, exist_ok=True)
    folder.mkdir()
    src,task=ion_input(prep,folder,key,meta['tasks'][key],key in args.qc_ion)
    base = 'gas_' + ('Nplus1' if key == 'N+1' else 'Nminus1')
    chk = folder / (base + '.chk')
    log = folder / (key + '.log')
    wave = folder / (key + '.fchk')
    env = os.environ.copy()
    with tempfile.TemporaryDirectory(prefix='fd_', dir=args.scratch) as wd:
        env['GAUSS_SCRDIR'] = str(Path(wd).resolve())
        if os.name == 'nt':
            env['GAUSS_EXEDIR'] = str(exe.parent)
            env['PATH'] = str(exe.parent) + os.pathsep + env['PATH']
            with (folder / 'console.txt').open('xb') as out:
                subprocess.run([str(exe), src.name, log.name], cwd=folder, env=env, check=True,
                               stdin=subprocess.DEVNULL, stdout=out, stderr=subprocess.STDOUT)
        else:
            with src.open('rb') as inp, log.open('xb') as out:
                subprocess.run([str(exe)], cwd=folder, env=env, check=True,
                               stdin=inp, stdout=out, stderr=subprocess.STDOUT)
        require(terminated(log.read_text(errors='replace')) and chk.stat().st_size, 'Incomplete Gaussian ' + key)
        with (folder / 'formchk.txt').open('xb') as out:
            subprocess.run([str(form), chk.name, wave.name], cwd=folder, env=env, check=True,
                           stdin=subprocess.DEVNULL, stdout=out, stderr=subprocess.STDOUT)
    _, rec = state([wave, log], meta['phase'], key, meta['charge'])
    match = frame(meta['z'], meta['xyz_A'], rec['z'], rec['xyz'])
    require(rec['level'] == meta['level'] and rec['electrons'] == task['electrons']
            and match['native_rows'] == list(range(1, len(meta['z']) + 1)),
            'Ion method, electrons or nuclear row IDs differ')
    save(folder / 'run.json', dict(state=key, gaussian=str(exe), formchk=str(form),
                                  GJF=task, S2=rec['s2'], frame=match, energy_Eh=rec['energy']))


def validate_delivery(root, bundle, profile):
    job, mols, rows, report = bundle
    charges, _, proof = resp_source.delivery(root, *bundle)
    if profile == 'pyd':
        validate_pair(job, rows, report)
        for info in proof['phases'].values():
            groups = [set(g) for g in info['selected_groups']]
            require([set(g) for g in info['released_CH2']] == [{28, 29}]
                    and all(not {28, 29}.intersection(g) for g in groups)
                    and all(set(s['hydrogens']) in groups for s in report['sites']
                            if len(s['hydrogens']) == 3), 'Check stage-2 CH2/CH3 constraints')
    inspection = read(root / 'analysis/inspection.json')
    logs = {p: next(r for r in inspection['files'][p] if not r['wave']) for p in PHASES}
    frequencies = logs['opt']['frequencies']
    members = {name: dict(net_charge_e=sum(float(r['resp2_e']) for r in data.values()),
                          count=len(data), C9_hydrogens=[r for r in data.values()
                          if r['element'] == 'H' and str(r['parent_row']) == '9'])
               for name, data in charges.items()}
    return dict(schema='agro-dft-charge-release-1', profile=profile, poses=report['members'],
                reference=job['reference'], job_sha256=report['job_sha256'], origin=job.get('origin'),
                charge_source='charges', audit=proof, members=members,
                energy_Eh={p: logs[p]['energy'] for p in PHASES},
                normal_modes=len(frequencies), min_frequency_cm_1=min(frequencies))


def ion_inputs(args, prep):
    if args.plus or args.minus:
        require(args.plus and args.minus and not args.execute, 'Supply both external ion pairs without --execute')
        return [*args.plus, *args.minus]
    outputs = []
    for key in IONS:
        recipe=dict(prepared_sha256=sha(prep/'prepared.json'))
        if key in args.qc_ion:
            recipe['scf']='qc,maxcycle=256'
        folder = run_stage(args.out, key, recipe, lambda dest: gaussian_ion(args, dest, key, prep))
        outputs.extend(folder / (key + ext) for ext in ('.log', '.fchk'))
    return outputs


def collect_summary(root):
    release = read(root / 'charges-ready.json')
    fields = read(root / 'fields/analysis.json')['phases']['gas']
    maps = read(root / 'esp/analysis/analysis.json')
    condensed = read(root / 'condensed/condensed.json')
    audit = read(root / 'fd/import.json')
    grid = read(root / 'fd/grid.json')
    wave = release['audit']['phases']['gas']['wave_sha256']
    require(fields['wave_sha256'] == wave == condensed['phases']['gas']['wave_sha256']
            and any(x['sha256'] == wave for x in audit['states']['N']['files'])
            and audit['prepared_sha256'] == sha(root / 'fd-inputs/gas/prepared.json')
            and not maps['esp_errors'] and set(maps['esp']) == {'gas', 'water'}
            and all(m['source_sha256'] == release['audit']['phases'][p]['wave_sha256']
                    for p, m in maps['esp'].items()), 'Mixed wavefunctions or missing results')
    warnings = list(fields['warnings']) + list(grid['warnings'])
    for name in ('fields', 'fd'):
        warnings.extend(read(root / name / 'visualization.json')['warnings'])
    ions = {k: dict(energy_Eh=s['energy'], S2=s['s2'], electrons=s['electrons'],
                    max_error_A=s['frame']['max_error_A'])
            for k, s in audit['states'].items()}
    summaries = {p: {k: m[k] for k in ('unit', 'min', 'max', 'limits', 'area_A2')}
                 for p, m in maps['esp'].items()}
    return dict(schema='agro-live-dft-1', status='REVIEW' if warnings else 'VERIFIED',
                warnings=warnings, charges=release, ESP=summaries, gas_frontier=fields['spectrum'],
                states=ions, vertical_EA_Eh=audit['vertical_EA_Eh'], FD_atom_sums=grid['atom_sums'],
                FD_integrals={f['key']: f['integral'] for f in grid['fields']},
                FD_pointwise_errors=grid['max_identity_errors'],
                plots=read(root / 'plots/manifest.json'))


def verify_run(args, bundle):
    root = args.out
    required = ['charges', 'fields', 'esp', 'condensed', 'fd-inputs', 'fd', 'plots']
    for name in required + [k for k in IONS if (root / (k + '.done.json')).is_file()]:
        saved = read(root / (name + '.done.json'))
        require(saved['files'] and products(root / name) == saved['files'], 'Changed outputs for ' + name)
    require(validate_delivery(root / 'charges', bundle, args.profile) == read(root / 'charges-ready.json'),
            'Release no longer matches the verified job')
    summary = collect_summary(root)
    require(summary == read(root / 'summary.json'), 'Summary changed')
    print('Audit', summary['status'], *summary['warnings'], sep='\n')


def main(args):
    job, root = args.job, args.out
    bundle = jobs.preflight(job)
    report = bundle[-1]
    if args.profile == 'pyd':
        validate_pair(bundle[0], bundle[2], report)
    require(args.threads > 0, 'Use a positive thread count')
    require(not args.qc_ion or (not args.plus and not args.minus and args.action in ('ions','all','fd')),
            'Use --qc-ion only with locally calculated ions')
    if args.action == 'check':
        print('Validated', report['members'], report['sites'], flush=True)
        return
    if args.action == 'verify':
        return verify_run(args, bundle)
    require(not args.execute or args.action in ('all', 'ions', 'fd'), 'Unexpected --execute for this action')
    root.mkdir(parents=True, exist_ok=True)
    job_id = dict(profile=args.profile, job_sha256=report['job_sha256'],
                  gjf_sha256={p: report['stages'][p]['sha256'] for p in PHASES})
    publish(root / 'job.json', job_id)
    runner = {}
    def mw_args():
        if not runner:
            engine = Engine(args.threads, args.multiwfn, args.settings)
            runner.update(engine=engine, tool=dict(multiwfn_sha256=digest(engine.exe),
                          settings_sha256=sha(engine.settings) if engine.settings.is_file() else None,
                          threads=engine.threads))
        engine = runner['engine']
        return ['--threads', args.threads, '--multiwfn', engine.exe] + (
            ['--settings', engine.settings] if engine.settings.is_file() else [])

    def stage(name, script, params, options, multi=False):
        if multi:
            params = [*params, *mw_args()]
            options = dict(options, **runner['tool'])
        def invoke(folder):
            subprocess.run(command(script, *params, '--out', folder), check=True)
        return run_stage(root, name, dict(job=job_id, options=options), invoke)

    workflow = 'p152/workflow.py'
    finite = 'p153/finite.py'
    electronic = 'p153/electronic.py'
    charges = root / 'charges'
    if args.action in ('charges', 'all'):
        files = neutral_files(args, report)
        inputs = [v for key, paths in files.items() for v in ['--' + key, *paths]]
        proof = {p: sorted(digest(f) for f in fs) for p, fs in files.items()}
        protect = ['--protect', '9'] if args.profile == 'pyd' else []
        stage('charges', workflow, ['analyze', '--job', job, *inputs, '--resp', 'both',
                                    '--esp', 'off', *protect], dict(neutral=proof), True)
    release = validate_delivery(charges, bundle, args.profile)
    publish(root / 'charges-ready.json', release)
    print('RESP2 independently verified:', root / 'charges-ready.json', flush=True)
    if args.action == 'charges':
        return
    common = ['--job', job, '--results', charges, '--phase', 'gas']
    vmd = ['--vmd', args.vmd] if args.vmd else ['--no-render']
    draw = ['--auto-iso', '--grid', args.grid, *vmd]
    spec = dict(release=sha(root / 'charges-ready.json'))
    images = dict(spec, vmd=bool(args.vmd), grid=args.grid)
    if args.action in ('all', 'prepare-ions', 'ions', 'fd'):
        gas = report['stages']['gas']
        mem = args.mem if args.mem is not None else int(gas['mem_GiB'])
        cores = args.cores if args.cores is not None else gas['cores']
        require(mem > 0 and cores > 0, 'Check ion memory and CPU count')
        prep = stage('fd-inputs', finite, ['prepare', *common, '--mem', mem, '--cores', cores],
                     dict(spec, mem=mem, cores=cores)) / 'gas'
        if args.action == 'prepare-ions':
            return
        ion = ion_inputs(args, prep)
        if args.action == 'ions':
            require(not args.plus, 'Use fd to import external ion wavefunctions')
            return
    if args.action in ('all', 'fields'):
        stage('condensed', electronic, ['condensed', *common, '--fukui', 'frozen', 'ow'], spec, True)
        stage('fields', electronic, ['analyze', *common, '--frontier', '--fukui', 'frozen', 'ow',
                                     *draw], images, True)
    if args.action in ('all', 'esp'):
        render = ['--render', '--vmd', args.vmd] if args.vmd else []
        stage('esp', workflow, ['analyze', '--job', job, '--results', charges / 'imported',
                                '--resp', 'off', '--esp', 'both', '--unit', args.unit,
                                '--grid', args.grid, *render], dict(images, unit=args.unit), True)
    if args.action in ('all', 'fd'):
        spacing = ['--spacing', args.fd_spacing] if args.fd_spacing is not None else []
        stage('fd', finite, ['analyze', '--prepared', prep, '--plus', *ion[:2], '--minus', *ion[2:],
                             *draw, *spacing], dict(images, spacing=args.fd_spacing,
                              prepared=sha(prep / 'prepared.json'), ions=[digest(f) for f in ion]), True)
    if args.action == 'all':
        stage('plots', 'p153/live_plots.py', ['--root', root],
              {k: sha(root / (k + '.done.json')) for k in ('fields', 'fd', 'esp', 'condensed')})
        publish(root / 'summary.json', collect_summary(root))
        verify_run(args, bundle)


if __name__ == '__main__':
    try:
        main(cli().parse_args())
    except Exception as exc:
        sys.exit('REVIEW: ' + str(exc))

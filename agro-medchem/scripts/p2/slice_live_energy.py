"""Extract an audited window of a completed 3ABV endpoint calculation. Never run a solver."""
import argparse
import csv
import math
from pathlib import Path
import shutil
import tempfile

import numpy as np
from scipy.spatial import cKDTree

from report_live_energy import (ALL_SITES, ATOL, CUTOFF_A, KEYS, MODELS, NAMES, POCKET,
                                TERMS, digest, provenance, read, require, table, write)


def _window(times):
    require(10 <= len(times) <= 1000 and all(type(t) is int for t in times)
            and 100 <= times[0] <= times[-1] <= 100000 and times[0] % 100 == 0
            and times == list(range(times[0], times[-1]+1, 100)),
            'Select a contiguous window with at least 10 frames on the 100 ps sampling clock')
    return dict(start_excluded_ps=times[0]-100, end_ps=times[-1], interval_ps=100)


def _read_csv(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, strict=True))


def _mapping(src, name):
    atoms = _read_csv(src / 'amber/atom-map.csv')
    sites, groups, ref = {}, {'REC': [], 'LIG': [], 'pocket': []}, {}
    require(len(atoms) == 7590, 'Incorrect complex atom count')
    for i, row in enumerate(atoms):
        comp = 'REC' if i < 7548 else 'LIG'
        site = row['chain'] + ':' + row['resid']
        resid = int(row['com_residue'])
        require(int(row['system_row']) == i+1 and comp == row['component']
                and int(row['component_row']) == i+1-(7548 if comp == 'LIG' else 0)
                and site == sites.setdefault(resid, site), 'Invalid atom or residue order')
        if not row['parent_system']:
            groups[comp].append(i)
            if site in POCKET:
                groups['pocket'].append(i)
        if comp == 'LIG':
            require(resid == 480 and site == 'L:1', 'Invalid ligand residue')
            ref[row['atom']] = int(row['reference_row'])
    require(sorted(sites) == list(range(1, 481)) and set(sites.values()) == ALL_SITES
            and sorted(ref.values()) == list(range(1, 43))
            and [ref['H28'], ref['H29']] == ([28, 29] if name == 'R-Pyd' else [29, 28]),
            'Incorrect residue coverage or ligand reference mapping')
    return [sites[i] for i in range(1, 481)], groups


def _samples(src, dest, name, times):
    prep = read(src / 'prepared.json')
    origin, files = prep['origin'], prep['files']
    require(origin['member'] == name and origin['interval_ps'] == 100
            and {'amber/atom-map.csv', 'amber/audit.json', 'samples/samples_A.npy',
                 'samples/times.csv'} <= files.keys(), 'Incomplete source preparation')
    clock = list(range(origin['start_excluded_ps'] + 100, origin['end_ps']+1, 100))
    require(all(origin[k] == v for k, v in _window(clock).items())
            and times[0] >= clock[0] and times[-1] <= clock[-1],
            'Selected times are outside the solved archive. No missing frames can be inferred.')
    for key, token in files.items():
        path = (src / key).resolve(strict=True)
        require(src in path.parents and digest(path) == token, 'Mismatched source file ' + key)
    audit = read(src / 'amber/audit.json')
    require(audit['member'] == name and audit['source'] == origin['source'], 'Unrelated Amber input')
    sites, groups = _mapping(src, name)
    x = np.load(src / 'samples/samples_A.npy', mmap_mode='r', allow_pickle=False)
    rows = _read_csv(src / 'samples/times.csv')
    require(x.shape == (len(clock), 7590, 3) and x.dtype == np.float32 and len(rows) == len(clock),
            'Invalid sample dimensions')
    # Global step includes equilibrium. It need not be the same for both supported routes.
    initial_step = int(rows[0]['step']) - clock[0]*500
    require(initial_step >= 0, 'Negative production start step')
    first = clock.index(times[0])
    picked, counts, worst = [], dict(detached=0, pocket_far=0), 0.
    for i, (row, t) in enumerate(zip(rows, clock)):
        near, pocket = float(row['nearest_A']), float(row['pocket_A'])
        require(int(row['frame']) == i+1 and float(row['time_ps']) == t
                and int(row['source_row']) == t//10+1 and int(row['step']) == initial_step+500*t
                and .8 < near <= pocket and math.isfinite(pocket), 'Bad source clock or distance')
        for key, d in (('detached', near), ('pocket_far', pocket)):
            flag = d > CUTOFF_A
            require(row[key] == str(flag), 'Changed distance flag')
            counts[key] += flag
        if not first <= i < first + len(times):
            continue
        xyz = x[i]
        require(np.isfinite(xyz).all(), 'Invalid sample coordinate')
        for key, d in (('REC', near), ('pocket', pocket)):
            actual = cKDTree(xyz[groups[key]]).query(xyz[groups['LIG']])[0].min()
            worst = max(worst, abs(float(actual)-d))
        picked.append(dict(frame=len(picked)+1, archive_frame=i+1, time_ps=t,
                           source_row=row['source_row'], step=row['step'], nearest_A=row['nearest_A'],
                           pocket_A=row['pocket_A'], detached=row['detached'], pocket_far=row['pocket_far'],
                           archive_pilot=row['pilot']))
    # Source distances were evaluated before conversion to float32 in samples_A.npy.
    require(worst < .00005 and [r['time_ps'] for r in picked] == times
            and all(prep[k] == v for k, v in counts.items()), 'Coordinate, clock or separation mismatch')
    original = dict(**counts, frames=len(clock), cutoff_A=CUTOFF_A,
                    times_sha256=files['samples/times.csv'],
                    review='--reviewed-separation' if counts['pocket_far'] else 'not_required')
    if counts['pocket_far']:
        require(read(src / 'separation-review.json') == original, 'Missing archived separation review')
    folder = dest / 'samples'
    folder.mkdir(parents=True)
    (dest / 'amber').mkdir()
    shutil.copyfile(src / 'amber/atom-map.csv', dest / 'amber/atom-map.csv')
    np.save(folder / 'samples_A.npy', x[first:first+len(times)], allow_pickle=False)
    table(folder / 'times.csv', picked)
    selected = {k: sum(r[k] == 'True' for r in picked) for k in counts}
    screen = dict(**selected, frames=len(times), cutoff_A=CUTOFF_A,
                  times_sha256=digest(folder / 'times.csv'),
                  review=original['review'] if selected['pocket_far'] else 'not_required')
    metadata = dict(origin=origin, prepared_sha256=digest(src / 'prepared.json'),
                    archive_frame_range=[first+1, first+len(times)], distance_check_max_A=worst,
                    archive_separation=original, separation=screen)
    return clock, sites, metadata


def _copy_table(src, dest, clock, times, sites, labels, decomp):
    head = ['frame', 'time_ps'] + (['site', 'residue'] if decomp else []) + list(TERMS)
    per_frame = len(sites) if decomp else 1
    with src.open(encoding='utf-8-sig', newline='') as f, dest.open(
            'x', encoding='utf-8-sig', newline='') as out:
        data, writer = csv.reader(f, strict=True), csv.writer(out)
        require(next(data, []) == head, 'Unexpected table format')
        writer.writerow(head)
        for j, t in enumerate(clock):
            selected = times[0] <= t <= times[-1]
            for k in range(per_frame):
                row = next(data, [])
                require(len(row) == len(head) and int(row[0]) == j+1 and float(row[1]) == t,
                        'Missing or reordered energy row')
                if decomp:
                    site, label = row[2:4]
                    require(site == sites[k] and label == labels.setdefault(site, label)
                            and KEYS.get(site, label) == label, 'Residue mismatch across frames or systems')
                if selected:
                    vals = list(map(float, row[-5:]))
                    require(all(map(math.isfinite, vals)) and abs(math.fsum(vals[:-1])-vals[-1]) <= ATOL+1.e-9,
                            'Non-finite or inconsistent selected energy')
                    writer.writerow([(t-times[0])//100+1] + row[1:])
        require(next(data, None) is None, 'Unexpected rows at end of table')


def _model(source, root, name, model, clock, times, sites, labels, metadata, proof):
    src = source / 'tables' / name / model
    info = read(src / 'manifest.json')
    original, selected = metadata['archive_separation'], metadata['separation']
    require(info['separation'] == original and info['detached'] == original['detached']
            and info.get('window', _window(clock)) == _window(clock) and info['converged'] is True
            and 'segments.json' in info['files'], 'Inconsistent archived sample evidence')
    # Follow the accepted blocks back to the exact preparation, without replaying any solver.
    seen, blocks = [], []
    for key, expected in sorted(read(src / 'segments.json').items()):
        require(key == 'chunk-%03d' % (len(blocks)+1), 'Bad archive block number')
        accepted = source / name / 'runs' / model / key / 'accepted.json'
        require(digest(accepted) == expected, 'Mismatched block proof')
        token = read(accepted)['token']
        require(token['model'] == model and token['prepared_sha'] == metadata['prepared_sha256']
                and token['indices'], 'Mismatched block preparation')
        seen.extend(token['indices'])
        blocks.append((key, expected))
    require(seen == list(range(len(clock))), 'Different archived block clocks')
    dest = root / 'tables' / name / model
    dest.mkdir(parents=True)
    for kind in ('energy.csv', 'decomp.csv'):
        _copy_table(src / kind, dest / kind, clock, times, sites, labels, kind == 'decomp.csv')
    write(dest / 'archive.json', dict(source_table=proof, archive_blocks=dict(blocks), **metadata))
    write(dest / 'manifest.json', dict(member=name, model=model, synthetic=False, unit='kcal/mol',
          converged=True, solver_executed=False, provenance_kind='archive_subset', window=_window(times),
          detached=selected['detached'], separation=selected,
          files={p.name:digest(p) for p in dest.iterdir()}))


def extract(source, out, times):
    """Write a separate analysis-only subset. Retain the original frame and time for every row."""
    source, out, times = Path(source).resolve(strict=True), Path(out).resolve(), list(times)
    window = _window(times)
    require(not out.exists() and source not in out.parents, 'Choose a new directory outside the source archive')
    inputs = provenance(source / 'tables', False)
    original = read(source / 'report/manifest.json')
    require(original['synthetic'] is False and original['inputs'] == inputs
            and original['entropy_included'] is False, 'Inputs differ from the accepted source report')
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=str(out.parent)) as tmp:
        root = Path(tmp) / 'subset'
        members, labels = {}, {}
        for name in NAMES:
            clock, sites, metadata = _samples(source / name, root / name, name, times)
            require(original['frames'] == len(clock) and original['time_ps'] == [clock[0], clock[-1]]
                    and original['stride_ps'] == 100, 'Time range differs from source report')
            members[name] = metadata
            for model in MODELS:
                _model(source, root, name, model, clock, times, sites, labels, metadata,
                       inputs[name + '/' + model])
        require(labels == original['decomp_sites'], 'Decomposition differs from source report')
        write(root / 'subset.json', dict(schema='3abv-archive-subset-1', provenance_kind='archive_subset',
              solver_executed=False, window=window, frames=len(times), members=members,
              source_report_sha256=digest(source / 'report/manifest.json'),
              files={p.relative_to(root).as_posix():digest(p) for p in sorted(root.rglob('*')) if p.is_file()}))
        root.rename(out)
    return out / 'tables'


if __name__ == '__main__':
    from window_live_energy import add_window_args, resolve_window
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--source', type=Path, default=Path('live-energy'))
    cli.add_argument('--out', type=Path, required=True)
    cli.add_argument('--analysis', type=Path, default=Path('live-analysis'))
    add_window_args(cli)
    a = cli.parse_args()
    print('Archive subset, no solver invoked:', extract(a.source, a.out, resolve_window(a)))

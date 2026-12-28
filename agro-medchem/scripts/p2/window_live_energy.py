"""Choose a common interval for both members before inspecting PB or GB energies."""
import argparse
import csv
from decimal import Decimal, InvalidOperation
import hashlib
import json
import math
from pathlib import Path

NAMES = ('R-Pyd', 'S-Pyd')
END_PS = 100000
STEP_PS = 100
SCHEMA = 'agro-endpoint-window-1'


def add_window_args(cli):
    group = cli.add_mutually_exclusive_group()
    group.add_argument('--window-ns', nargs=2, metavar=('START', 'END'),
                       help='Production interval (start,end] in ns, multiples of 0.1 ns')
    group.add_argument('--duration-ns', help='Use the last D ns of production, e.g. 5')
    group.add_argument('--window-file', type=Path, help='Selection exported from the offline window chooser')
    group.add_argument('--recommend', action='store_true', help='Select the recommended last 10 ns explicitly')


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def ps(ns):
    try:
        n = Decimal(str(ns))
    except (InvalidOperation, ValueError):
        raise ValueError('Enter time in ns')
    check(n.is_finite() and 0 <= n <= 100, 'Time outside 0–100 ns')
    check(n == Decimal(int(n * 10))/10, 'Use 0.1 ns increments')
    return int(n * 1000)


def clock(lo, hi):
    check(all(type(v) is int and 0 <= v <= END_PS and v % STEP_PS == 0 for v in (lo, hi)),
          'Expected aligned 100 ps boundaries within the 100 ns production run')
    check(hi - lo >= STEP_PS * 10, 'At least 1 ns is required for the 10-frame pilot at 100 ps spacing')
    return list(range(lo + STEP_PS, hi + 1, STEP_PS))


def origin_window(root):
    found = []
    if root is not None:
        for name in NAMES:
            p = Path(root)/name/'prepared.json'
            if p.is_file():
                o = json.loads(p.read_text(encoding='utf-8-sig'))['origin']
                check(o['member'] == name and o['interval_ps'] == STEP_PS, 'Unexpected sampling record')
                found.append(clock(o['start_excluded_ps'], o['end_ps']))
    check(not found or all(w == found[0] for w in found), 'Existing R/S windows disagree')
    return found[0] if found else None


def energy_folder(times):
    return 'live-energy-%g-%gns' % ((times[0]-STEP_PS)/1000, times[-1]/1000)


def resolve_window(a):
    saved = origin_window(getattr(a, 'energy', None) or getattr(a, 'out', None))
    choice = getattr(a, 'window_file', None)
    if choice:
        data = json.loads(Path(choice).read_text(encoding='utf-8-sig'))
        check(data.get('schema') == SCHEMA and data.get('interval_ps') == STEP_PS, 'Wrong window file format')
        selected = clock(data['start_excluded_ps'], data['end_ps'])
        check(data['frames'] == len(selected), 'Wrong number of selected frames')
    elif getattr(a, 'window_ns', None) is not None:
        selected = clock(*(ps(t) for t in a.window_ns))
    elif getattr(a, 'duration_ns', None) is not None:
        selected = clock(END_PS - ps(a.duration_ns), END_PS)
    elif saved is not None and not getattr(a, 'recommend', False):
        if getattr(a,'action',None) in ('prepare','pilot','run') and len(saved)>100:
            raise ValueError('This directory contains a longer window. Use a new output directory for the '
                             '10 ns recommendation, or explicitly confirm the original --window-ns %g %g.' %
                             ((saved[0]-STEP_PS)/1000,saved[-1]/1000))
        selected = saved
        print('Reusing previously prepared window. Choose a new output directory to change the interval.')
    else:
        selected = clock(90000, END_PS)
    check(saved is None or saved == selected, 'Window differs from previous preparation. Use a new output directory.')
    print('Production window (%g, %g] ns, %d samples per system at 100 ps' %
          ((selected[0] - STEP_PS)/1000, selected[-1]/1000, len(selected)))
    return selected


def diagnostics(analysis):
    results = {}
    for name in NAMES:
        folder = analysis/name/'metrics'
        raw = (folder/'timeseries.csv').read_bytes()
        info = json.loads((folder/'result.json').read_text(encoding='utf-8-sig'))
        digest = hashlib.sha256(raw).hexdigest()
        check(info['member'] == name and info['preview'] is False and info['files']['timeseries.csv'] == digest,
              'Unexpected metrics source or modified data for '+name)
        series = []
        for j, r in enumerate(csv.DictReader(raw.decode('utf-8-sig').splitlines(), strict=True)):
            check(int(r['row']) == j+1 and float(r['relative_ps']) == j*10, 'Gap or duplicate in '+name)
            row = [float(r[k]) for k in ('protein_A','ligand_pose_A','pocket_nearest_A')]
            check(all(math.isfinite(x) and x >= 0 for x in row), 'Invalid RMSD or distance')
            series.append(row)
        check(len(series) == info['count'] == 10001, 'Need verified 0–100 ns production metrics')
        results[name] = dict(metrics_sha256=digest, values=series)
    return results


def summary(series, lo, hi):
    points = series[lo//10+1:hi//10+1]
    mid = len(points)//2
    def delta(i):
        return (math.fsum(r[i] for r in points[mid:])-math.fsum(r[i] for r in points[:mid])) / mid
    return dict(n=len(points),protein_delta_A=delta(0),pose_delta_A=delta(1),
                max_pocket_A=max(r[2] for r in points),pocket_far=sum(r[2]>8 for r in points))


def publish(a):
    times = resolve_window(a)
    lo, hi = times[0]-STEP_PS, times[-1]
    data = diagnostics(a.analysis)
    record = dict(schema=SCHEMA, start_excluded_ps=lo, end_ps=hi, interval_ps=STEP_PS,
                  frames=len(times), source='production-relative', members=list(NAMES))
    view = dict(selected=record, data=data)
    html = Path(__file__).with_name('window-picker.html').read_text(encoding='utf-8')
    html = html.replace('/*WINDOW_DATA*/', json.dumps(view,separators=(',',':')).replace('<',r'\u003c'))
    a.out.mkdir(parents=True)
    def write(name, obj):
        (a.out/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2),encoding='utf-8')
    write('window.json',record)
    write('diagnostics.json',{name:dict(metrics_sha256=item['metrics_sha256'],**summary(item['values'],lo,hi))
                              for name,item in data.items()})
    with (a.out/'frame-map.csv').open('x',encoding='utf-8-sig',newline='') as f:
        rows = csv.writer(f)
        rows.writerow(['sample','relative_ps','production_row_1based','R_pocket_A','S_pocket_A'])
        for idx, t in enumerate(times,1):
            rows.writerow([idx,t,1+t//10]+[data[n]['values'][t//10][2] for n in NAMES])
    (a.out/'index.html').write_text(html,encoding='utf-8')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    add_window_args(parser)
    parser.add_argument('--analysis',type=Path,default=Path('live-analysis'))
    parser.add_argument('--out',type=Path,required=True)
    publish(parser.parse_args())

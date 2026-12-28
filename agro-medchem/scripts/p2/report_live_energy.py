"""Summarize validated, entropy-free end-point energy tables for 3ABV mode B."""
import argparse
import csv
import hashlib
import html
import json
import math
from pathlib import Path
import re
import tempfile
from decimal import Decimal, InvalidOperation
from functools import lru_cache
from types import SimpleNamespace

import numpy as np
from scipy.stats import t as student


NAMES = ('R-Pyd', 'S-Pyd')
MODELS = ('PB', 'GB')
TERMS = ('vdw', 'eel', 'polar', 'nonpolar', 'total')
LABELS = ('vdW', 'Coulomb', 'Polar', 'Nonpolar', 'Total')
KEYS = {'B:173': 'TRP', 'C:46': 'ARG', 'D:91': 'TYR', 'L:1': 'LIG'}
RANGE = {'B': (9, 247), 'C': (6, 143), 'D': (35, 136), 'L': (1, 1)}
ALL_SITES = {f'{c}:{n}' for c, (lo, hi) in RANGE.items() for n in range(lo, hi + 1)}
POCKET = set('B:169 B:170 B:172 B:173 B:216 B:218 C:29 C:30 C:33 C:34 C:35 C:39 C:42 C:43 C:46 C:47 D:90 D:91'.split())
N = 800
CUTOFF_A = 8.
PS = np.arange(20100, 100001, 100)
_EXPECTED_CLOCK = None
ATOL = .03
SCHEMA = '3abv-energy-report-1'


def require(condition, why):
    if not condition:
        raise ValueError(why)


def _clock(times):
    values = list(times)
    require(10 <= len(values) <= 1000 and all(
        isinstance(t, (int, np.integer)) and not isinstance(t, bool)
        and 0 < t <= 100000 and t % 100 == 0 for t in values)
        and all(b-a == 100 for a, b in zip(values, values[1:])),
        'Expected 10–1000 consecutive production times on the 100 ps clock')
    return tuple(map(int, values))


def _select(times):
    """Only infer the window when the driver did not pin a particular clock."""
    global PS, N
    values = _clock(times)
    require(_EXPECTED_CLOCK is None or values == _EXPECTED_CLOCK, 'Unexpected energy window')
    PS = np.asarray(values, dtype=np.int64)
    N = len(values)


def configure(times):
    """Pin the expected production timestamps, preserving the legacy 800-frame default on import."""
    global _EXPECTED_CLOCK
    _EXPECTED_CLOCK = _clock(times)
    _select(_EXPECTED_CLOCK)


def window():
    return dict(start_excluded_ps=int(PS[0])-100, end_ps=int(PS[-1]), interval_ps=100)


def range_ns():
    return f'({(PS[0]-100)/1000:g}, {PS[-1]/1000:g}] ns'


def checked_tables(source):
    """Determine and cross-check complete input clocks. This command never subsets energy rows."""
    first = None
    for name in NAMES:
        for model in MODELS:
            base = source / name / model
            with (base / 'energy.csv').open(encoding='utf-8-sig', newline='') as f:
                periods = []
                for i, r in enumerate(csv.DictReader(f, strict=True), 1):
                    t = float(r['time_ps'])
                    require(int(r['frame']) == i and t.is_integer() and i <= 1000, 'Invalid frame/time')
                    periods.append(int(t))
            clock = _clock(periods)
            if first is None:
                first = clock
                _select(clock)
            require(clock == first, f'Energy clocks differ for {name}/{model}')
            doc = read(base / 'manifest.json')
            require(doc.get('window', window()) == window(), 'Window metadata mismatch')


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(2**20), b''):
            h.update(chunk)
    return h.hexdigest()


def read(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))


def write(path, data):
    with path.open('x', encoding='utf8', newline='\n') as f:
        f.write(data if isinstance(data, str) else json.dumps(data, allow_nan=False, ensure_ascii=False, indent=2))


def table(path, records, keys=None):
    with path.open('x', encoding='utf-8-sig', newline='') as f:
        out = csv.DictWriter(f, fieldnames=keys or list(records[0]))
        out.writeheader()
        out.writerows(records)


def provenance(source, preview):
    require(type(preview) is bool, 'preview must be boolean')
    result = {}
    for name in NAMES:
        for model in MODELS:
            folder = source / name / model
            index = folder / 'manifest.json'
            key = name + '/' + model
            proof = read(index)
            require(proof['member'] == name and proof['model'] == model and proof['synthetic'] is preview,
                    'Wrong member, model or synthetic status for ' + key)
            require(proof.get('unit', 'kcal/mol') == 'kcal/mol' and proof.get('converged', True) is True
                    and not proof.get('failed_frames') and not proof.get('unconverged_frames'),
                    'Invalid units or unconverged source for ' + key)
            files = proof['files']
            require(isinstance(files, dict) and {'energy.csv', 'decomp.csv'} <= files.keys(),
                    'Missing energy/decomposition evidence for ' + key)
            for filename, expected in files.items():
                target = (folder / filename).resolve(strict=True)
                require(folder.resolve() in target.parents and target.is_file() and digest(target) == expected,
                        'Digest or path mismatch for ' + key + '/' + filename)
            result[key] = dict(manifest_sha256=digest(index), files=files)
            if proof.get('provenance_kind') == 'archive_subset':
                require(proof.get('solver_executed') is False, 'Archive subset cannot claim a new calculation')
                result[key]['archive_subset'] = True
    require(len({p.get('archive_subset', False) for p in result.values()}) == 1,
            'Do not combine archive subsets with new solver outputs')
    return result


def separation(source):
    """PB and GB share one sampled trajectory. Keep legacy unknowns distinct from zero."""
    results = {}
    for n in NAMES:
        pair = []
        for m in MODELS:
            obj = read(source / n / m / 'manifest.json')
            protein = obj.get('detached')
            require(protein is None or (type(protein) is int and 0 <= protein <= N),
                    'Invalid detached count')
            record = obj.get('separation')
            if record is None:
                record = dict(frames=N, detached=protein, pocket_far=None, review='missing',
                              cutoff_A=CUTOFF_A if protein is not None else None, times_sha256=None)
            else:
                pocket = record['pocket_far']
                require(record['frames'] == N and record['cutoff_A'] == CUTOFF_A
                        and type(protein) is int and type(pocket) is int and protein <= pocket <= N
                        and record['detached'] == protein and re.fullmatch('[0-9a-f]{64}', record['times_sha256'])
                        and record['review'] == ('--reviewed-separation' if pocket else 'not_required'),
                        'Invalid separation evidence for ' + n)
            pair.append(record)
        require(pair[0] == pair[1], 'PB/GB separation mismatch for ' + n)
        results[n] = pair[0]
    return results


def separation_notes(records):
    lines = []
    for n, r in records.items():
        def show(k):
            v = r[k]
            return '缺失' if v is None else f'{v}/{N} 帧（{v/N:.2%}）'
        review = {'missing': '旧记录缺少复核信息', 'not_required': '未触发复核',
                  '--reviewed-separation': '已通过 --reviewed-separation 确认保留完整时间窗'}[r['review']]
        lines.append(f"{n} 的配体与口袋重原子最短距离大于 8 Å 的样本为{show('pocket_far')}，"
                     f"与全蛋白重原子最短距离大于 8 Å 的样本为{show('detached')}。{review}。")
        if r['pocket_far']:
            lines.append(f"{n} 有 {r['pocket_far']-r['detached']} 帧远离口袋但距蛋白其他部位仍在 8 Å 内。"
                         "距离仅作筛查，需结合时序和接触判断。完整时间窗可能混合多种状态，不能直接当作结合态能量。")
    return lines


def records(path, decomp):
    prefix = ['frame', 'time_ps'] + (['site', 'residue'] if decomp else [])
    with path.open(encoding='utf-8-sig', newline='') as f:
        reader = csv.reader(f, strict=True)
        header = prefix + list(TERMS)
        require(next(reader, []) == header, 'Expected exact columns in ' + str(path))
        for number, row in enumerate(reader, 2):
            require(len(row) == len(header), f'Bad field count at {path}:{number}')
            frame = int(row[0])
            require(1 <= frame <= N and float(row[1]) == PS[frame-1],
                    f'Invalid frame/time at {path}:{number}')
            values = tuple(map(float, row[-5:]))
            require(all(math.isfinite(x) for x in values), f'Non-finite energy at {path}:{number}')
            residual = abs(math.fsum(values[:4]) - values[4])
            require(residual <= ATOL + 1.e-9, f'Component sum differs at {path}:{number}')
            yield frame - 1, row[2:-5], values, residual


def ordered(site):
    chain, number = site.split(':')
    return chain, int(number)


def load(folder):
    e = np.zeros((N, len(TERMS)))
    count = 0
    peak = local_peak = 0.
    for i, _, values, residual in records(folder / 'energy.csv', False):
        require(i == count, 'Duplicated, missing or reordered energy frame')
        e[i] = values
        count += 1
        peak = max(peak, residual)
    require(count == N, 'Incomplete energy series')
    labels = {}
    arrays = {}
    for i, (site, residue), values, residual in records(folder / 'decomp.csv', True):
        require(re.fullmatch(r'[BCDL]:[1-9]\d{0,2}', site) and
                re.fullmatch(r'[A-Z][A-Z0-9]{1,3}', residue), 'Invalid decomposition site or label')
        chain, number = ordered(site)
        lo, hi = RANGE[chain]
        require(lo <= number <= hi and KEYS.get(site, residue) == residue,
                'Wrong chain, residue or ligand for ' + site)
        if site not in labels:
            labels[site] = residue
            arrays[site] = np.full_like(e, np.nan)
        require(labels[site] == residue and np.isnan(arrays[site][i, 0]),
                'Duplicate or inconsistent residue at ' + site + ', frame ' + str(i + 1))
        arrays[site][i] = values
        local_peak = max(local_peak, residual)
    require({'B:173', 'D:91', 'L:1'} <= labels.keys(), 'Missing B:173, D:91 or L:1')
    require(all(np.isfinite(array).all() for array in arrays.values()), 'Missing residue frame')
    return SimpleNamespace(energy=e, labels=labels, sites=arrays, error=peak, decomp_error=local_peak)


@lru_cache(maxsize=128)
def _partitions(size, count):
    """Use contiguous blocks differing by at most one frame; retain the entire trajectory."""
    width, extra = divmod(size, count)
    edges = [j*width + min(j, extra) for j in range(count+1)]
    return list(zip(edges, edges[1:]))


def _display_blocks():
    return _partitions(N, 8 if N == 800 else max(4, min(10, N//10)))


def _estimate_blocks(g):
    # Preserve the published blocking rule for legacy 800-frame analyses.
    if N == 800:
        return N // next((w for w in (100, 200, 400, 800) if w >= 2*g), N)
    # Use at least 1 ns per block and at least 2g samples. Fewer than four
    # blocks is inadequate for estimating uncertainty, even on a short run.
    return max(1, min(10, N // max(10, math.ceil(2*g))))


def series(values):
    """Initial monotone positive sequence for scalar statistical inefficiency g >= 1."""
    x = np.asarray(values, dtype=np.float64)
    require(x.shape == (N,) and np.isfinite(x).all(), f'Need {N} finite values')
    mean = float(np.mean(x))
    sd = float(np.std(x, ddof=1))
    drift = float(x[N//2:].mean() - x[:N//2].mean())
    result = dict(frames=N, mean=mean, sd=sd, last_minus_first_half=drift,
                  tau_int_ps=None, effective_frames=None, block_ns=None, blocks=0, block_se=None,
                  low95=None, high95=None, status='constant')
    if sd <= 1.e-12:
        return result
    centered = x - mean
    rho = np.correlate(centered, centered, 'full')[N-1:] / np.dot(centered, centered)
    # Only the last unpaired *lag* is excluded for odd N, never a frame.
    pairs = np.minimum.accumulate(rho[:N-N%2].reshape(-1, 2).sum(axis=1))
    g = min(float(N), max(1., 2*float(pairs[pairs > 0].sum()) - 1.))
    n = _estimate_blocks(g)
    flags = []
    if n < 4:
        flags.append('few_blocks')
    if abs(drift) >= .5 * sd:
        flags.append('half_drift')
    result.update(tau_int_ps=g*50., effective_frames=N/g, block_ns=N/(10*n), blocks=n)
    if n >= 4:
        if N % n == 0:
            se = float(np.std(x.reshape(n, -1).mean(axis=1), ddof=1) / math.sqrt(n))
        else:
            weighted = sum((b-a)*(float(x[a:b].mean())-mean)**2 for a,b in _partitions(N, n))
            se = math.sqrt(weighted / ((n-1)*N))
        if se > 1.e-12:
            result['block_se'] = se
            if not flags:
                half = float(student.ppf(.975, n-1))*se
                result.update(low95=mean-half, high95=mean+half)
        else:
            flags.append('constant_blocks')
    result['status'] = ','.join(flags) if flags else 'descriptive'
    return result


def difference(r, s):
    """Independent trajectories. Never subtract same-numbered R and S frames to estimate uncertainty."""
    delta = s['mean'] - r['mean']
    result = dict(R_mean=r['mean'], S_mean=s['mean'], S_minus_R=delta, block_se=None,
                  df=None, low95=None, high95=None, status='insufficient')
    if r['block_se'] is None or s['block_se'] is None:
        return result
    a, b = r['block_se']**2, s['block_se']**2
    se = math.sqrt(a+b)
    result['block_se'] = se
    if r['status'] != 'descriptive' or s['status'] != 'descriptive':
        result['status'] = 'review_drift'
        return result
    df = (a+b)**2 / (a*a/(r['blocks']-1) + b*b/(s['blocks']-1))
    half = float(student.ppf(.975, df))*se
    result.update(df=df, low95=delta-half, high95=delta+half,
                  status='includes_zero' if abs(delta) <= half else 'descriptive')
    return result


def windows(model, r, s):
    rows = []
    for i, j in ((0, N), (0, N//2), (N//2, N), (N//4, N), (3*N//4, N)):
        a, b = float(r[i:j].mean()), float(s[i:j].mean())
        rows.append(dict(model=model, start_exclusive_ns=(PS[i]-100)/1000, end_inclusive_ns=PS[j-1]/1000, frames=j-i,
                         R_mean=a, S_mean=b, S_minus_R=b-a))
    return rows


def blocks(meta, values):
    return [dict(meta, block=i+1, start_exclusive_ns=(PS[a]-100)/1000, end_inclusive_ns=PS[b-1]/1000,
                 frames=b-a, mean=float(values[a:b].mean()), sd=float(values[a:b].std(ddof=1)))
            for i, (a,b) in enumerate(_display_blocks())]


def anomalies(meta, values):
    mid = float(np.median(values))
    mad = float(np.median(abs(values - mid)))
    if mad < 1.e-12:
        return []
    z = (values - mid)/(mad*1.4826)
    return [dict(meta, frame=int(i+1), time_ps=int(PS[i]), value=float(values[i]), robust_z=float(z[i]))
            for i in np.flatnonzero(abs(z) > 6)]


def summarize(root, entries, preview):
    clock = []
    checks = []
    paired = []
    windows_all = []
    flags = []
    summaries = {}
    contrasts = {}
    by_block = []
    alerts = []
    names = entries[NAMES[0], MODELS[0]].labels
    require(preview or set(names) == ALL_SITES, 'Production needs all 479 protein residues and L:1')
    sites = sorted(names, key=ordered)
    for (name, model), batch in entries.items():
        require(batch.labels == names, 'Residue identities or coverage differ across batches')
        meta = dict(member=name, model=model)
        coverage = set(names) == ALL_SITES
        discrepancy = (sum(v[:, -1] for v in batch.sites.values()) - batch.energy[:, -1]) if coverage else None
        checks.append(dict(meta, frames=N, sites=len(sites), full_coverage=coverage,
                           max_energy_residual=batch.error, max_decomp_residual=batch.decomp_error,
                           max_abs_site_sum_minus_total=(float(abs(discrepancy).max()) if coverage else None)))
        cumulative = np.cumsum(batch.energy[:, -1]) / np.arange(1, N + 1)
        for i, x in enumerate(batch.energy):
            clock.append(dict(meta, frame=i+1, time_ps=int(PS[i]), **dict(zip(TERMS, x)),
                              cumulative_total=cumulative[i]))
        for site in [None, *sites]:
            array = batch.energy if site is None else batch.sites[site]
            for k, term in enumerate(TERMS):
                key = dict(meta, term=term)
                if site:
                    key.update(site=site, residue=names[site])
                summary = dict(key, **series(array[:, k]))
                summaries[name, model, site, term] = summary
                if not site or term == 'total':
                    by_block.extend(blocks(key, array[:, k]))
                if site is None:
                    alerts.extend(anomalies(key, array[:, k]))
        if model == 'GB':
            pb = entries[name, 'PB'].energy
            for k, term in enumerate(TERMS):
                paired.append(dict(member=name, term=term, comparison='PB_minus_GB_within_member',
                                   **series(pb[:, k] - batch.energy[:, k])))
    for model in MODELS:
        for site in [None, *sites]:
            for term in TERMS:
                both = [summaries[n, model, site, term] for n in NAMES]
                meta = dict(model=model, term=term)
                if site:
                    meta.update(site=site, residue=names[site])
                contrasts[model, site, term] = dict(meta, **difference(*both))
        contrast = contrasts[model, None, 'total']
        if contrast['status'] != 'descriptive':
            flags.append(model + '_' + contrast['status'])
        ws = windows(model, *(entries[n, model].energy[:, -1] for n in NAMES))
        windows_all.extend(ws)
        if len({np.sign(r['S_minus_R']) for r in ws}) > 1:
            flags.append(model + '_window_direction')
    if len({np.sign(contrasts[m, None, 'total']['S_minus_R']) for m in MODELS}) > 1:
        flags.append('model_direction')
    if alerts:
        flags.append('extreme_values_retained')
    for records, file in [(summaries.values(), 'summary'), (contrasts.values(), 'differences'),
                          (by_block, 'blocks')]:
        table(root / (file + '.csv'), [q for q in records if 'site' not in q])
        table(root / ('decomp-' + file + '.csv'), [q for q in records if 'site' in q])
    table(root / 'checks.csv', checks)
    table(root / 'timeseries.csv', clock)
    table(root / 'windows.csv', windows_all)
    table(root / 'paired-models.csv', paired)
    table(root / 'outliers.csv', alerts, ['member', 'model', 'term', 'frame', 'time_ps', 'value', 'robust_z'])
    return SimpleNamespace(entries=entries, sites=sites, names=names, summaries=summaries,
        contrasts=contrasts, flags=flags, preview=preview, windows=windows_all, outliers=len(alerts))


def number(x, digits=2):
    return '—' if x is None else f'{x:.{digits}f}'


def interval(row):
    return '—' if row['low95'] is None else f"[{row['low95']:.2f}, {row['high95']:.2f}]"


def comparison(q, model):
    d = q.contrasts[model, None, 'total']
    return [model] + [number(d[k]) for k in ('R_mean', 'S_mean', 'S_minus_R', 'block_se')] + [
            interval(d), d['status']]


def plot(root, q):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.figure import Figure
    from matplotlib.ticker import FixedLocator, NullFormatter
    from matplotlib.text import Text
    from matplotlib import rc_context, cm

    figs = root / 'figures'
    figs.mkdir()
    pages = []
    complete = set(q.sites) == ALL_SITES
    ink, slate = '#172F45', '#536578'
    shades = ['#454B87', '#B33422']
    unit = 'kcal/mol'
    stamp = 'SYNTHETIC TEST' if q.preview else ('3ABV   /   archived frames' if q.archive else '3ABV   /   Mode B')
    scale = 210 / 25.4 / 12
    groups = _display_blocks()
    mids = [(PS[i] - 100 + PS[j-1])/2000 for i, j in groups]
    def page(title, sub, height=7.6):
        f = Figure(figsize=(12.0, height), facecolor='white')
        FigureCanvasAgg(f)
        f.text(.064, 1-.34/height, title, fontsize=16, color=ink, weight='bold', va='center')
        f.text(.944, 1-.34/height, stamp, ha='right', va='center',
               color='#A65023' if q.preview else slate, weight='bold', fontsize=10)
        f.text(.064, 1-.67/height, sub, fontsize=10, color=slate, va='center')
        return f
    def end(f, stem, note):
        f.text(.064, .21/f.get_figheight(), note, fontsize=9, color=slate, va='center')
        f.text(.944, .21/f.get_figheight(), f'{len(pages)+1:02d}', ha='right', fontsize=9, color=slate)
        f.canvas.draw()
        for ax in f.axes:
            ax.grid(False, which='both')
            if getattr(ax, '_energy_continuous_y', False):
                low, high = sorted(ax.get_ylim())
                ticks = [v for v in ax.get_yticks() if low-1e-10 <= v <= high+1e-10]
                ax.yaxis.set_minor_locator(FixedLocator([(a+b)/2 for a,b in zip(ticks,ticks[1:])]))
                ax.yaxis.set_minor_formatter(NullFormatter())
                ax.tick_params(axis='y', which='minor', length=2, width=1, color=slate)
        # The report layout is authored on a 12-inch canvas; preserve proportions
        # and actual 1 pt strokes when exporting the 210 mm page.
        for text in f.findobj(Text):
            text.set_fontsize(text.get_fontsize()*scale)
        f.set_size_inches(12*scale, f.get_figheight()*scale)
        for ext in ['png', 'svg']:
            f.savefig(figs / (stem + '.' + ext), dpi=300)
        pdf.savefig(f, dpi=300)
        pages.append(stem)
        f.clear()
    def style(ax, continuous=True):
        for side in ('right', 'top'):
            ax.spines[side].set_visible(False)
        for side in ('left', 'bottom'):
            ax.spines[side].set_color('#9AABB8')
        ax._energy_continuous_y = continuous
        ax.tick_params(axis='both', labelsize=9, color=slate, length=4, width=1)
    def simple_table(f, where, headings, matrix, widths):
        ax = f.add_axes(where)
        ax.axis('off')
        t = ax.table(cellText=matrix, colLabels=headings, colWidths=widths, loc='center',
                     cellLoc='center', colLoc='center', bbox=[0, 0, 1, 1])
        t.auto_set_font_size(False)
        t.set_fontsize(9)
        for (r, c), cell in t.get_celld().items():
            cell.set_linewidth(.4)
            cell.set_edgecolor('white')
            cell.set_facecolor(ink if r == 0 else '#EFF4F7' if r % 2 else '#F8FAFC')
            cell.get_text().set_color('white' if r == 0 else ink)
            cell.get_text().set_weight('bold' if r == 0 else 'normal')
    def overview():
        f = page('End-point estimates and sampling checks',
                 f'R-Pyd and S-Pyd   /   B, C and D subunits   /   {N} frames per trajectory   /   {range_ns()}   /   kcal/mol')
        f.text(.064, .844, 'Model-specific means and independent-trajectory differences', color=ink, weight='bold')
        simple_table(f, [.064, .675, .88, .145],
                     ['Model', 'R-Pyd', 'S-Pyd', 'S − R', 'Block SE', '95% block interval', 'Diagnostic'],
                     [comparison(q, m) for m in MODELS], [.10, .11, .11, .11, .11, .22, .24])
        f.text(.064, .617, 'Sampling within each trajectory', color=ink, weight='bold')
        items = []
        for m in MODELS:
            for n in NAMES:
                r = q.summaries[n, m, None, 'total']
                items.append([m + '   /   ' + n, number(r['sd']), number(r['effective_frames'], 1),
                              number(r['tau_int_ps'], 1), number(r['block_ns'], 2), str(r['blocks']),
                              number(r['block_se']), number(r['last_minus_first_half'])])
        simple_table(f, [.064, .366, .88, .23],
            ['Series', 'Frame SD', 'Eff. frames', 'τ int / ps', 'Block / ns', 'Blocks', 'Block SE', 'Half shift'],
            items, [.17, .11, .13, .12, .11, .09, .11, .16])
        caveats = [
            'Read a positive S − R as a lower R estimate within that model. The two solvent models are reported separately.',
            f'{len(groups)} blocks show time dependence. Error estimates use correlation-adjusted blocks. Half shift is late minus early.',
            'Intervals describe sampling within each run. A dash means inadequate blocks, drift, or an unresolved variance.',
            'One trajectory per member supplies no independent replication. No entropy, membrane, metal or cofactor terms were added.',
            'Residue decomposition does not estimate mutation free energies. No experimental potency ranking can be inferred.']
        for i, text in enumerate(caveats):
            f.text(.064, .302-i*.047, text, color=slate, fontsize=9.6)
        end(f, 'overview', 'Sampling checks do not validate a binding pose. Review ligand escape and subunit stability alongside the estimates.')
    def trajectories():
        f = page('Time series and cumulative means', 'Independent runs   /   PB and GB on the same snapshots within each member   /   kcal/mol')
        axes = f.subplots(2, 2, sharex=True, sharey='col')
        f.subplots_adjust(left=.09, right=.95, top=.827, bottom=.124, hspace=.32, wspace=.21)
        for row, m in enumerate(MODELS):
            for col, label in enumerate(('Frame estimate', 'Cumulative mean')):
                ax = axes[row, col]
                style(ax)
                ax.set_title(f'MM/{m}SA   ·   {label}', fontsize=11)
                ax.set_xlim((PS[0]-100)/1000, PS[-1]/1000)
                if not col:
                    ax.set_ylabel(unit)
                if row:
                    ax.set_xlabel('Production time / ns')
                for j, n in enumerate(NAMES):
                    values = q.entries[n, m].energy[:, -1]
                    if col:
                        values = values.cumsum()/np.arange(1, N+1)
                    ax.plot(PS/1000, values, color=shades[j], lw=1,
                            alpha=1 if col else .82, label=n)
        axes[0, 0].legend(frameon=False, fontsize=9, ncol=2)
        end(f, 'trajectories', f'All {N} selected frames are retained. Cumulative means start at {PS[0]/1000:g} ns. No smoothing or interpolation.')
    def blocks_and_terms():
        f = page('Block means and energy components',
                 f'{len(groups)} consecutive blocks   /   Each component retains its original sign   /   kcal/mol')
        axes = f.subplots(2, 2, sharey='row')
        f.subplots_adjust(left=.095, right=.95, top=.825, bottom=.128, hspace=.48, wspace=.12)
        for j, m in enumerate(MODELS):
            top, bottom = axes[:, j]
            for ax in (top, bottom):
                style(ax)
                if not j:
                    ax.set_ylabel(unit)
            top.set_title('MM/' + m + 'SA', fontsize=11)
            for k, n in enumerate(NAMES):
                energy = q.entries[n, m].energy
                top.plot(mids, [energy[a:b, -1].mean() for a,b in groups],
                         'o-', color=shades[k], label=n, lw=1, ms=3.)
                mu = energy.mean(axis=0)
                offset = np.arange(len(mu)) + (k-.5)*.38
                bottom.bar(offset, mu, width=.365, color=shades[k])
                for x, y, term in zip(offset, mu, TERMS):
                    value = q.summaries[n, m, None, term]['block_se']
                    if value is not None:
                        bottom.errorbar(x, y, yerr=value, color=ink, capsize=2.1, lw=1)
            top.set_xticks(mids[::2] if len(groups)>6 else mids)
            top.set_xlabel('Block midpoint / ns')
            bottom.set_xticks(range(len(TERMS)))
            bottom.set_xticklabels(LABELS)
        axes[0, 0].legend(frameon=False, ncol=2, fontsize=9)
        end(f, 'components', 'Whiskers show one block SE where estimable. Polar solvation and direct Coulomb terms should be considered together.')
    def decomposition():
        pocket = [s for s in q.sites if s in POCKET or (not complete and s != 'L:1')]
        limit = max(.01, max(abs(q.summaries[n, m, s, 'total']['mean'])
                             for s in pocket for n in NAMES for m in MODELS)) * 1.08
        max_diff = max(.01, max(abs(q.contrasts[m, s, 'total']['S_minus_R']) for s in pocket for m in MODELS))
        for start in range(0, len(pocket), 20):
            sites = pocket[start:start+20]
            f = page('Residue contributions and S − R differences',
                     'Pocket sites   /   Original chain and residue numbers   /   kcal/mol',
                     height=max(5.6, 2.55 + .32 * len(sites)))
            axes = f.subplots(1, 3, gridspec_kw=dict(width_ratios=[1., 1., .53]), squeeze=False)[0]
            h = f.get_figheight()
            f.subplots_adjust(left=.137, right=.878, wspace=.14, top=1-1.25/h, bottom=.91/h)
            y = np.arange(len(sites))
            for j, model in enumerate(MODELS):
                ax = axes[j]
                style(ax, continuous=False)
                ax.set_title('MM/' + model + 'SA', fontsize=11)
                for k, name in enumerate(NAMES):
                    vals = [q.summaries[name, model, s, 'total']['mean'] for s in sites]
                    ax.barh(y + (k-.5)*.37, vals, height=.35, color=shades[k], label=name)
                ax.set(xlim=(-limit, limit), ylim=(len(y)-.5, -.5), xlabel=unit)
                ax.set_yticks(y)
                ax.set_yticklabels([] if j else [q.names[s] + ' ' + s for s in sites])
            heat = axes[2]
            d = np.array([[q.contrasts[m, s, 'total']['S_minus_R'] for m in MODELS] for s in sites])
            plot = heat.pcolormesh(np.arange(3)-.5, np.arange(len(y)+1)-.5, d, cmap=cm.RdBu_r,
                                   vmin=-max_diff, vmax=max_diff, edgecolors='none')
            heat.set(ylim=(len(y)-.5, -.5), xticks=[0, 1], yticks=[])
            heat.set_xticklabels(MODELS)
            heat.set_title('S − R', fontsize=11)
            for (i, j), value in np.ndenumerate(d):
                heat.text(j, i, f'{value:+.2f}', color='white' if abs(value) > .57*max_diff else ink,
                          ha='center', va='center', fontsize=8)
            f.colorbar(plot, cax=f.add_axes([.9, .91/h, .013, 1-2.16/h]))
            handles, legends = axes[0].get_legend_handles_labels()
            f.legend(handles, legends, loc='upper right', bbox_to_anchor=(.945, 1-.54/h),
                     ncol=2, frameon=False, fontsize=9)
            end(f, 'residues-%02d' % (start//20 + 1),
                'Fixed axes across pages. Ligand row L:1 is reported separately in the tables. Colour indicates a signed difference only.')
    def whole_protein():
        if not complete:
            return
        f = page('Full protein decomposition',
                 'All 479 residues   /   Chain-specific PDB numbering   /   Contributions within each model and S − R contrasts')
        axes = f.subplots(3, 1)
        f.subplots_adjust(left=.114, right=.872, top=.84, bottom=.107, hspace=.64)
        limit = max(.01, max(abs(q.summaries[n, m, s, 'total']['mean'])
                    for n in NAMES for m in MODELS for s in q.sites if s != 'L:1'))
        delta = max(.01, max(abs(q.contrasts[m, s, 'total']['S_minus_R'])
                    for m in MODELS for s in q.sites if s != 'L:1'))
        limit = max(limit, delta)
        for chain, ax in zip('BCD', axes):
            sites = [s for s in q.sites if s[0] == chain]
            vals = []
            for model in MODELS:
                for n in NAMES:
                    vals.append([q.summaries[n, model, s, 'total']['mean'] for s in sites])
                vals.append([q.contrasts[model, s, 'total']['S_minus_R'] for s in sites])
            lo, hi = RANGE[chain]
            mark = ax.pcolormesh(np.arange(lo, hi+2) - .5, np.arange(7)-.5, vals, cmap=cm.RdBu_r,
                                 vmin=-limit, vmax=limit, shading='flat')
            ax.set(ylim=(5.5, -.5), title='Chain ' + chain)
            ax.set_yticks(range(6))
            ax.set_yticklabels(['PB   R', 'PB   S', 'PB   S − R', 'GB   R', 'GB   S', 'GB   S − R'])
            ax.tick_params(labelsize=8, length=2)
        f.colorbar(mark, cax=f.add_axes([.9, .17, .013, .61]), label=unit)
        end(f, 'all-residues', 'One symmetric colour scale across the three chains. L:1 has a separate row in the data tables.')
    with rc_context({'font.size': 10, 'font.sans-serif': ['Arial','DejaVu Sans'], 'font.family':'sans-serif',
                     'axes.titleweight': 'bold', 'axes.linewidth': 1, 'text.color': ink, 'axes.grid': False,
                     'axes.labelcolor': ink, 'pdf.fonttype': 42, 'svg.fonttype': 'none'}):
        with PdfPages(root / 'report.pdf') as pdf:
            overview()
            trajectories()
            blocks_and_terms()
            decomposition()
            whole_protein()
    return pages


def discussion(q):
    lines = []
    if q.preview:
        lines.append('本报告只使用合成能量表验证统计与画图流程。所有数值均无物理解释。')
    if q.archive:
        lines.append('本报告按生产时间重新统计已计算的能量与分解表，沿用历史求解结果，未重新运行能量求解器。')
    if N <= 100:
        lines.append('当前时窗不超过 10 ns。此处仅描述窗内采样，不能据此认定收敛或代表整条轨迹。')
    lines.extend(separation_notes(q.separation))
    for m in MODELS:
        row = q.contrasts[m, None, 'total']
        delta = row['S_minus_R']
        status = row['status']
        base = f'MM/{m}SA 的 S−R 均值差为 {delta:+.2f} kcal/mol。'
        if not q.preview and abs(delta) >= .005:
            base += ('R' if delta > 0 else 'S') + ' 的端点估计均值较低。'
        if status == 'includes_zero':
            base += '单轨迹分块区间跨越或触及零，方向仍不确定。'
        elif row['low95'] is None:
            base += '存在时间漂移、方差无法分辨或可用时间块不足，未给出区间。'
        else:
            base += '分块区间仅反映本次采样波动。'
        if m + '_window_direction' in q.flags:
            base += '更换统计时窗后差值方向发生变化。'
        lines.append(base)
        for n in NAMES:
            stats = q.summaries[n, m, None, 'total']
            if stats['status'] != 'descriptive':
                lines.append(f"{n} 的 {m} 总量估计有效帧数为 {number(stats['effective_frames'], 1)}，"
                             f"后 {N-N//2} 帧与前 {N//2} 帧均值相差 {stats['last_minus_first_half']:+.2f} kcal/mol。"
                             f"当前诊断为 {stats['status']}，请先检查分段均值和采样状态。")
    if 'model_direction' in q.flags:
        lines.append('PB 和 GB 的差值方向不一致，应复查溶剂模型敏感性。两个模型分别报告，不做合并平均。')
    if q.outliers:
        lines.append(f'发现 {q.outliers} 个偏离中位数较远的分项或总量观测，全部保留。详见 outliers.csv。')
    if not q.preview:
        for m in MODELS:
            d = {t: q.contrasts[m, None, t]['S_minus_R'] for t in TERMS}
            lines.append(f"{m} 的范德华项差值为 {d['vdw']:+.2f}，直接静电为 {d['eel']:+.2f}，"
                         f"极性溶剂化为 {d['polar']:+.2f}，静电与极性项之和为 {d['eel'] + d['polar']:+.2f}，"
                         f"非极性项为 {d['nonpolar']:+.2f} kcal/mol。各项差值均按 S−R 计算。")
        for site in ['B:173', 'D:91', 'C:46']:
            pb, gb = [q.contrasts[m, site, 'total'] for m in MODELS]
            inconsistent = np.sign(pb['S_minus_R']) != np.sign(gb['S_minus_R'])
            note = '两种模型给出的差值方向不一致。' if inconsistent else ''
            if any(v['status'] != 'descriptive' for v in (pb, gb)):
                note += '至少一个模型的分块区间触及零或无法估计，方向仍需复核。'
            lines.append(f"{site} {q.names[site]} 的逐残基贡献差值 S−R 为 PB {pb['S_minus_R']:+.3f}、"
                         f"GB {gb['S_minus_R']:+.3f} kcal/mol。" + note)
        lines.append('逐残基贡献包含多种相互作用和溶剂效应。判断 B173 或 D91 是否形成氢键，'
                     '请结合相同时间窗的供受体距离、角度与占有率，不能单凭分解能量判断。')
    lines.extend([
        'GB 总表非极性项由 cpptraj 表面积计算，逐残基分解使用 Sander 的面积。PB 的非极性项也可能没有全部分解。'
        '各残基之和与总表的差额保留在 checks.csv 中，不将差额分摊到残基。',
        '本次只报告不含构象熵的单轨迹端点估计。每个成员只有一次生产轨迹。相邻快照可能相关，时间块无法替代独立重复。',
        '对每个模型，R 与 S 按独立轨迹传播分块标准误。同一成员的 PB 与 GB 使用相同帧，可按帧配对查看模型差异。'
        '所有区间仅供评估采样稳定性，不进行显著性判定，也不对逐残基结果做多重比较推断。',
        f'使用生产相对时间 {range_ns()} 的 {N} 帧，每 100 ps 一帧。输入已等间隔抽样，无法恢复更快的相关过程。'
        '应结合配体离开口袋、亚基接触、构象占比、累计均值和前后半段漂移复核采样有效性。'
        '若轨迹包含真实解离，整窗平均会混合不同状态，不能直接解释成结合态能量。',
        '模式 B 仅包含 B、C、D 三链与配体，省略膜、金属和辅因子。L:1 的贡献不代表体系总能，残基贡献无法直接预测突变效应。'
        '这些数据不能单独确定实验亲和力、抑制活性或对映选择性。'])
    return lines


def web(root, q, pages):
    def grid(head, records):
        def cells(values, tag):
            return '<tr>' + ''.join('<'+tag+'>'+html.escape(str(v))+'</'+tag+'>' for v in values) + '</tr>'
        return ('<div class="scroll"><table><thead>' + cells(head, 'th') + '</thead><tbody>' +
                ''.join(cells(row, 'td') for row in records) + '</tbody></table></div>')
    title = ('合成数据预演' if q.preview else '生产轨迹') + ' · 3ABV 与 Pyd 端点能量分析'
    summary = grid(['模型', 'R 均值', 'S 均值', 'S−R', '分块标准误', '95% 分块区间', '诊断'],
                   [comparison(q, model) for model in MODELS])
    sampling = []
    for n in NAMES:
        for m in MODELS:
            r = q.summaries[n, m, None, 'total']
            sampling.append([n, m, number(r['sd']), number(r['effective_frames'], 1),
                             number(r['tau_int_ps'], 1), number(r['block_ns'], 2), r['blocks'],
                             number(r['last_minus_first_half']), r['status']])
    precision = grid(['成员', '模型', '帧间 SD', '有效帧数', '积分时间 ps', '平均块长 ns', '块数', '后半−前半', '诊断'],
                     sampling)
    highlights = []
    for s in KEYS:
        if s not in q.sites:
            continue
        for m in MODELS:
            d = q.contrasts[m, s, 'total']
            highlights.append([s, q.names[s], m] + [number(d[k], 3) for k in ('R_mean', 'S_mean', 'S_minus_R')]
                              + [interval(d), d['status']])
    key_table = grid(['原始编号', '残基', '模型', 'R 均值', 'S 均值', 'S−R', '95% 分块区间', '诊断'], highlights)
    text = discussion(q)
    body = ''.join('<p>'+html.escape(p)+'</p>' for p in text)
    plots = ''.join(f'<figure><a href="figures/{stem}.svg"><img loading="lazy" src="figures/{stem}.png" '
                    f'alt="{stem}"></a><figcaption><a href="figures/{stem}.svg">SVG</a> · '
                    f'<a href="figures/{stem}.png">300 dpi PNG</a></figcaption></figure>' for stem in pages)
    links = ' '.join(f'<a href="{p.name}">{p.stem}</a>' for p in sorted(root.glob('*.csv')))
    coverage = ('全部 479 个蛋白质残基及配体' if set(q.sites) == ALL_SITES else
                f'合成测试子集，含配体共 {len(q.sites)} 个位点')
    style = """body{margin:0;background:#f4f7fa;color:#172f45;font:16px/1.72 system-ui,sans-serif}
    main{max-width:1040px;margin:auto;padding:32px 5vw}h1{font-size:clamp(22px,3.2vw,34px);line-height:1.3}
    h2{font-size:21px;margin:2.1em 0 .7em}a{color:#09638f}p{margin:.78em 0}figure{margin:22px 0}
    img{width:100%;display:block}figcaption{margin:5px 0;text-align:right;font-size:14px}
    .scroll{overflow:auto}table{border-collapse:collapse;width:100%;white-space:nowrap;font-variant-numeric:tabular-nums}
    td,th{padding:10px;text-align:right}th{background:#173852;color:white}td{border-bottom:1px solid #ccdbe4}
    tr:nth-child(odd){background:#fff}nav a{display:inline-block;margin:0 1em .5em 0}
    .note{border-left:4px solid #c9611e;padding:1em;background:#fff}small{color:#536578}"""
    markup = f"""<!doctype html><html lang="zh-CN"><meta charset="utf-8">
    <meta name="viewport" content="width=device-width,initial-scale=1"><title>{title}</title>
    <style>{style}</style><main><h1>{title}</h1>
    <p>R-Pyd 与 S-Pyd · 简化模式 B · {range_ns()} · 每体系 {N} 帧 · 能量单位 kcal/mol</p>
    <nav><a href="report.pdf">下载 PDF</a><a href="#checks">采样诊断</a>
    <a href="#sites">关键残基</a><a href="#figures">图表</a><a href="#tables">数据表</a></nav>
    <h2>两种溶剂模型的端点估计</h2>{summary}
    <small>正差值表示 R 的本次均值更低。负差值表示 S 的本次均值更低。缺失区间以横线显示。</small>
    <section class="note">{body}</section><h2 id="checks">采样诊断</h2>{precision}
    <p>按 {len(_display_blocks())} 个连续时间块展示变化。标准误单独按自相关确定块数，不能整除时按各块帧数加权。少于 4 个可用块、方差无法分辨或前后半段均值差达到帧间标准差的一半时，不报告区间。漂移阈值仅用于筛查。</p>
    <h2 id="sites">关键残基与配体</h2><p>分解覆盖{coverage}。位点按原始 PDB 链及残基号对齐。</p>{key_table}
    <h2 id="figures">时间序列、分项及残基分解</h2>{plots}
    <h2 id="tables">可复核数据表</h2><nav>{links}</nav>
    <p><a href="manifest.json">文件摘要与源数据标识</a></p></main></html>"""
    write(root / 'index.html', markup)
    write(root / 'discussion.md', '# ' + title + '\n\n' + '\n\n'.join(text) + '\n')
    return text


def outputs(root):
    return {p.relative_to(root).as_posix(): digest(p) for p in sorted(root.rglob('*'))
            if p.is_file() and p != root / 'manifest.json'}


def verify(out, source=None):
    root = Path(out)
    obj = read(root / 'manifest.json')
    require(obj['schema'] == SCHEMA and type(obj['synthetic']) is bool and
            obj['files'] == outputs(root), 'Changed energy report')
    start, end = obj['time_ps']
    require(type(start) is int and type(end) is int and 100 <= start <= end <= 100000
            and end % 100 == 0 and obj['stride_ps'] == 100, 'Invalid energy time domain')
    _select(range(start, end+1, 100))
    require(obj['frames'] == N and obj.get('window', window()) == window(), 'Frame count/window mismatch')
    if source:
        require(provenance(Path(source), obj['synthetic']) == obj['inputs'], 'Energy inputs changed')
        checked_tables(Path(source))
        require([int(PS[0]), int(PS[-1])] == [start, end], 'Wrong energy source window')
        if 'separation' in obj:
            require(separation(Path(source)) == obj['separation'], 'Separation evidence changed')
    with (root / 'timeseries.csv').open(encoding='utf-8-sig', newline='') as f:
        rows = list(csv.DictReader(f))
    require(len(rows) == 4*N, 'Wrong total energy record count')
    for m in MODELS:
        means = []
        for n in NAMES:
            group = [r for r in rows if r['member'] == n and r['model'] == m]
            require(len(group) == N and all(int(r['frame']) == i+1 and float(r['time_ps']) == PS[i]
                                            for i, r in enumerate(group)), 'Energy clock changed')
            y = np.array([float(r['total']) for r in group])
            require(np.allclose([float(r['cumulative_total']) for r in group], y.cumsum()/np.arange(1, N+1),
                                rtol=0, atol=1.e-9), 'Cumulative total changed')
            means.append(series(y))
        actual = obj['comparisons'][m]
        expected = difference(*means)
        require(actual.keys() == expected.keys() and all(
                math.isclose(actual[k], value, rel_tol=1.e-9, abs_tol=1.e-10)
                if isinstance(value, float) else actual[k] == value
                for k, value in expected.items()), 'Difference or uncertainty changed')
    return obj


def analyze(source, out, *, preview=False):
    source, out = Path(source), Path(out)
    require(not out.exists(), 'Use a new report directory')
    proof = provenance(source, preview)
    checked_tables(source)
    screen = separation(source)
    entries = {(n, m): load(source / n / m) for n in NAMES for m in MODELS}
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='endpoints_', dir=str(out.parent)) as tmp:
        root = Path(tmp) / 'results'
        root.mkdir()
        q = summarize(root, entries, preview)
        q.archive = all(v.get('archive_subset', False) for v in proof.values())
        q.separation = screen
        for n, record in screen.items():
            if record['pocket_far'] is None:
                q.flags.append(n + '_separation_missing')
            elif record['pocket_far']:
                q.flags.append(n + '_pocket_separation')
        pages = plot(root, q)
        commentary = web(root, q, pages)
        summary = dict(schema=SCHEMA, synthetic=preview, inputs=proof, unit='kcal/mol', frames=N,
                       time_ps=[int(PS[0]), int(PS[-1])], stride_ps=100, window=window(),
                       archive_subset=q.archive, decomp_sites=q.names,
                       full_coverage=set(q.sites) == ALL_SITES, entropy_included=False,
                       independent_replicates=False, outlier_observations_retained=q.outliers,
                       status='SYNTHETIC' if preview else ('REVIEW' if q.flags else 'DESCRIPTIVE'),
                       separation=screen, comparisons={m: difference(*(q.summaries[n, m, None, 'total'] for n in NAMES))
                                    for m in MODELS}, flags=q.flags, discussion=commentary,
                       pages=pages, files=outputs(root))
        write(root / 'manifest.json', summary)
        verified = verify(root, source)
        root.rename(out)
    return verified


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', required=True, type=Path)
    parser.add_argument('--out', required=True, type=Path)
    parser.add_argument('--preview', action='store_true')
    parser.add_argument('--window-ns', nargs=2, metavar=('START','END'),
                        help='Check that tables cover exactly (START, END] ns, sampled every 100 ps')
    args = parser.parse_args()
    if args.window_ns:
        try:
            lo, hi = (Decimal(x) for x in args.window_ns)
            if not (0 <= lo < hi <= 100 and lo % Decimal('.1') == hi % Decimal('.1') == 0):
                raise ValueError
            configure(range(int(lo*1000)+100, int(hi*1000)+1, 100))
        except (InvalidOperation, ValueError):
            parser.error('Use 100 ps-aligned endpoints spanning at least 1 ns within 0 to 100 ns')
    result = analyze(args.source, args.out, preview=args.preview)
    print(result['status'], args.out / 'index.html')

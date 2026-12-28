"""Paired SDH mode B analysis over replayable, full-solute, unwrapped trajectory streams."""
from pathlib import Path
from types import SimpleNamespace
import hashlib
import os
import tempfile

import numpy as np
from rdkit import Chem

import frames284 as frames
import models284 as models
import motion282 as mo
import stats284 as stats
import view284
from mw import read, require, save, sha, table
from poses import csvrows

NAMES = frames.NAMES
INDEX = ('row', 'step', 'relative_ps', 'part')
SCHEMA = 'agro-live-modes-1'


def options():
    return SimpleNamespace(start_ps=20000, end_ps=100000, frame_ps=10, sample_ps=100,
                           fit='backbone', pca_group='ca', temperature_K=300., bins=20,
                           low_kcal=1., min_hits=3, max_regions=3,
                           cluster_pcs=2, clusters=4, seed=42)


def digest(x):
    return hashlib.sha256(np.asarray(x, dtype='<f8').tobytes()).hexdigest()


def samples(stream, opts):
    """Read the entire input clock. The sample phase is fixed in physical time."""
    step0 = prev_part = stride = None
    count = 0
    for row, (ix, xyz) in enumerate(stream(), 1):
        require(row <= opts.end_ps // opts.frame_ps + 1, 'Unexpected frames after production end')
        stamp = {key: int(ix[key]) if key != 'relative_ps' else float(ix[key]) for key in INDEX}
        ps = (row - 1) * opts.frame_ps
        require(all(stamp[k] == ix[k] for k in INDEX) and stamp['row'] == row and
                abs(stamp['relative_ps'] - ps) < 1.e-5 and stamp['part'] >= 1,
                'Inconsistent solute row, relative time or segment at row ' + str(row))
        if step0 is None:
            step0 = stamp['step']
        elif stride is None:
            stride = stamp['step'] - step0
        require(stride is None or (stride > 0 and stamp['step'] == step0 + (row - 1) * stride),
                'Missing, duplicate or irregular production step at row ' + str(row))
        require(prev_part is None or prev_part <= stamp['part'], 'Backward segment number')
        prev_part = stamp['part']
        count = row
        if opts.start_ps < ps <= opts.end_ps and ps % opts.sample_ps == 0:
            x = np.asarray(xyz, dtype=np.float64)
            require(x.shape == (mo.N, 3) and np.isfinite(x).all(), 'Invalid selected solute geometry')
            yield stamp, x
    require(count == opts.end_ps // opts.frame_ps + 1, 'Incomplete trajectory, expected time 0 through 100 ns')


def collect(c, stream, ref, opts, folder):
    folder.mkdir()
    name = c.name
    ca = c.groups['C_alpha']
    ids = c.groups['Backbone']
    key, ligand = frames.key_ids(c.rows)
    stamps, checks, hashes, transforms, positions, lig, distances = [], [], [], [], [], [], []
    for stamp, x in samples(stream, opts):
        try:
            metrics = c.tracker.validate(x)
            tr = frames.p.b.fit(x, ref, ids, None)
            y = frames.p.b.transform(x, tr)
            error = float(np.max(abs((y - tr[3]) @ tr[:3].T - x)))
            require(error < 1.e-8 and np.linalg.det(tr[:3]) > .999999, 'Improper rigid-body mapping')
            stamps.append(stamp)
            hashes.append(digest(x))
            transforms.append(tr)
            positions.append(y[ca])
            lig.append(y[mo.P:].copy())
            distances.append(np.linalg.norm(y[key] - y[ligand], axis=1))
            checks.append([np.linalg.det(tr[:3]), error, *metrics])
        except Exception as exc:
            raise ValueError(f"{name} row {stamp['row']}: {exc}") from exc
    require(len(stamps) == 800, 'Unexpected number of 100 ps samples')
    qc = np.asarray(checks)
    transforms = np.asarray(transforms)
    np.savez_compressed(folder / 'transforms.npz', matrices=transforms, whole_sha256=np.array(hashes),
                        **{k: np.array([ix[k] for ix in stamps]) for k in INDEX})
    table(folder / 'atoms.csv', c.lig)
    table(folder / 'solute.csv', c.rows)
    return SimpleNamespace(n=name, ca=np.asarray(positions), lig=np.asarray(lig), dist=np.asarray(distances),
        masks=None, tr=transforms, times=stamps, hashes=hashes,
        qc=dict(count=len(stamps), first=stamps[0], last=stamps[-1], identity=c.identity,
                own_start_sha256=digest(c.ref), common_start_sha256=digest(ref),
                min_det=float(qc[:, 0].min()), max_inverse_A=float(qc[:, 1].max()),
                max_bond_change_A=float(qc[:, 2].max()), max_H_change_A=float(qc[:, 3].max()),
                min_abs_C9_volume_A3=float(abs(qc[:, 4]).min()), parts=sorted({ix['part'] for ix in stamps})))


def representative(prefix, c, x, y, stamp, tr, preview):
    # No box or velocities are present in the solute stream. An empty matrix explicitly
    # marks this in P2.8.4's NPZ convention, so its atom-by-atom reader can be reused.
    box = np.empty((0, 3), dtype=float)
    np.savez_compressed(prefix.with_suffix('.npz'), whole_A=x, aligned_A=y, source_box_A=box, **stamp)
    mode = 'SYNTHETIC PREVIEW' if preview else 'PRODUCTION'
    remarked = f"REMARK   {mode} SOLUTE FRAME {stamp['row']} STEP {stamp['step']} NO BOX"
    lines = [remarked] + frames.export281.pdb(c.rows, y).splitlines()[1:-1]
    for i in range(mo.P, mo.N):
        lines.append('CONECT%5d' % (i + 1) + ''.join('%5d' % (j + 1) for j in sorted(c.adj[i])))
    save(prefix.with_suffix('.pdb'), '\n'.join(lines + ['END', '']))
    mol = frames.p.b.placed(c.mol, y[mo.P:])
    mol.SetProp('_Name', f"{mode} {c.name} frame {stamp['row']}")
    for i, atom in enumerate(mol.GetAtoms(), 1):
        atom.SetAtomMapNum(i)
    save(prefix.with_suffix('.sdf'), Chem.MolToMolBlock(mol) + '\n>  <R_reference_rows>\n' +
         ' '.join(v['reference_row'] for v in c.lig) + '\n\n$$$$\n')
    frames.verify_rep(prefix, c, tr, stamp, digest(x))


def extract(c, stream, opts, v, requested, projections, folder, preview):
    targets = {}
    for tag, index in requested.items():
        targets.setdefault(index, []).append(tag)
    records = []
    dest = folder / 'representatives'
    dest.mkdir()
    for i, (stamp, x) in enumerate(samples(stream, opts)):
        require(stamp == v.times[i] and digest(x) == v.hashes[i], 'Stream changed during second pass')
        if i not in targets:
            continue
        y = frames.p.b.transform(x, v.tr[i])
        require(abs(y[c.groups['C_alpha']] - v.ca[i]).max() < 1.e-8 and
                abs(y[mo.P:] - v.lig[i]).max() < 1.e-8, 'Wrong representative frame')
        for tag in targets.pop(i):
            representative(dest / tag, c, x, y, stamp, v.tr[i], preview)
            records.append(dict(id=tag, member=c.name, source_digest=v.hashes[i], **projections[i]))
    require(not targets and len(records) == len(requested), 'Incomplete representative extraction')
    records.sort(key=lambda row: row['id'])
    table(folder / 'representatives.csv', records)
    return records


def block_stats(folder, projections, clusters):
    # Four consecutive windows expose time dependence. They are not independent replicates.
    blocks = []
    for block in range(4):
        subset = projections[block * 200:(block + 1) * 200]
        def mean(k):
            return float(np.mean([r[k] for r in subset]))
        counts = np.bincount([r['cluster'] for r in subset], minlength=clusters + 1)[1:]
        blocks.append(dict(start_exclusive_ns=20 + 20*block, end_inclusive_ns=40 + 20*block,
            frames=len(subset), PC1_mean_A=mean('PC1_A'), PC2_mean_A=mean('PC2_A'),
            B173_O16_mean_A=mean('B173_O16_A'), D91_O16_mean_A=mean('D91_O16_A'),
            **{'cluster_%d_pct' % k: float(100 * size / len(subset)) for k, size in enumerate(counts, 1)}))
    table(folder / 'blocks.csv', blocks)
    return blocks


def plots(root, fields, scores, clusters, overview, opts, preview):
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib import cm
    from copy import copy

    folder = root / 'figures'
    folder.mkdir()
    members = ('#116B96', '#D06B1D')
    hues = ('#136586', '#DC8436', '#269A79', '#9762B0')
    ink = '#173753'
    muted = '#587081'
    mode = 'SYNTHETIC PREVIEW' if preview else '3ABV   /   SDH, chains B–D'
    def page(title, nr=1, nc=2, height=5):
        fig = Figure(figsize=(12.6, height), facecolor='white')
        FigureCanvasAgg(fig)
        axes = fig.subplots(nr, nc, squeeze=False)
        fig.text(.062, 1-.29/height, title, va='center', color=ink, fontsize=15, weight='bold')
        fig.text(.962, 1-.29/height, mode, ha='right', va='center', color=muted, fontsize=10)
        fig.subplots_adjust(left=.078, right=.96, top=1-.85/height, bottom=.81/height,
                            hspace=.43, wspace=.26)
        for ax in axes.flat:
            ax.tick_params(labelsize=9, length=3, color=muted)
            for k in ('top', 'right'):
                ax.spines[k].set_visible(False)
            for k in ('left', 'bottom'):
                ax.spines[k].set_color('#92A5B1')
        return fig, axes
    def publish(fig, stem, note):
        fig.text(.062, .15/fig.get_figheight(), note, color=muted, fontsize=9)
        fig.savefig(folder / (stem + '.png'), dpi=210)
        pdf.savefig(fig, dpi=210)
        fig.clear()

    with PdfPages(folder / 'modes.pdf') as pdf:
        fig, panels = page('Shared principal components and cluster populations', 2, 2, 8.7)
        axes = panels.ravel()
        bins = np.arange(1, opts.clusters + 1)
        for j, name in enumerate(NAMES):
            points = scores[j]
            axes[0].scatter(*points[:, :2].T, s=9, lw=0, alpha=.5, label=name,
                            color=members[j], rasterized=True)
            hist = fields[name]['pc'][0]
            edges = hist['x_edges']
            profile = stats.energy(hist['count'].sum(axis=1), opts.temperature_K)
            axes[1].plot((edges[1:] + edges[:-1])/2, profile, '.-', lw=1.5, color=members[j], label=name)
            fraction = [np.mean(clusters[j] == k)*100 for k in bins]
            axes[2].bar(bins + (j-.5)*.37, fraction, width=.36, color=members[j], label=name)
            t = np.arange(1, len(points) + 1)*.1 + 20
            axes[3].scatter(t, clusters[j] + (j-.5)*.23, c=members[j], s=3, label=name, rasterized=True)
        def percentage(value):
            return f"{value:.5f}" if value < .1 or value >= 99.9 else f"{value:.2f}"
        axes[0].set(xlabel=f"PC1  ({percentage(overview['PC1_pct'])}%)  / Å",
                    ylabel=f"PC2  ({percentage(overview['PC2_pct'])}%)  / Å", title='Pooled Cα projections')
        axes[0].legend(frameon=False, fontsize=9)
        axes[1].set(xlabel='PC1 / Å', ylabel='Relative free energy / kcal mol⁻¹', title='Marginal profile')
        axes[2].set(xticks=bins, xlabel='Joint cluster', ylabel='Population / %', ylim=(0, 100),
                    title='Occupancy by member')
        axes[2].legend(frameon=False, fontsize=9)
        axes[3].set(xlim=(20, 100), yticks=bins, xlabel='Production time / ns', ylabel='Joint cluster',
                    title='Assignment over time')
        publish(fig, 'pca-clusters', f"20–100 ns, 100 ps sampling. Backbone fit to the R-Pyd start. "
                f"Member mean differences account for {overview['between_pct']:.2f}% of total variance.")
        fig, panels = page('Relative free-energy landscapes', 2, 2, 9.2)
        fig.subplots_adjust(right=.88, wspace=.30, hspace=.44)
        peak = max(float(np.nanmax(f['dG'])) for entry in fields.values() for f, _ in entry.values())
        zone = copy(cm.viridis)
        zone.set_bad('#ECF0F4')
        for col, name in enumerate(NAMES):
            for row, field in enumerate(('pc', 'site')):
                f, picks = fields[name][field]
                ax = panels[row, col]
                tile = ax.pcolormesh(f['x_edges'], f['y_edges'], f['dG'].T, cmap=zone, vmin=0,
                                     vmax=max(.01, peak), shading='flat', rasterized=True)
                for entry in picks:
                    a, b = entry['bin_x'], entry['bin_y']
                    x = f['x_edges'][a:a+2].mean()
                    y = f['y_edges'][b:b+2].mean()
                    ax.scatter(x, y, c='white', edgecolors=ink, s=120, zorder=2, lw=.7)
                    ax.text(x, y, str(entry['region']), fontsize=8, weight='bold', color=ink,
                            ha='center', va='center')
                labels = ('PC1 / Å', 'PC2 / Å') if not row else ('B173 NE1–O16 / Å', 'D91 OH–O16 / Å')
                ax.set(xlabel=labels[0], ylabel=labels[1], title=name)
        fig.colorbar(tile, cax=fig.add_axes([.912, .25, .014, .5]), label='Relative free energy / kcal mol⁻¹')
        publish(fig, 'fel', 'Independent zero for each panel at 300 K. Grey cells have no samples. Numbers mark peak bins of selected low regions.')
        matrices = []
        for n in NAMES:
            with np.load(root / n / 'dccm.npz', allow_pickle=False) as data:
                matrices.append(data['correlations'])
                labels = list(data['labels'][:479])
        edges = np.cumsum([0] + [sum(k.startswith(ch + ':') for k in labels) for ch in 'BCD'] + [27])
        fig, panels = page('Dynamic cross-correlation matrices', 1, 3, 5.7)
        fig.subplots_adjust(bottom=.27, top=.81, left=.052, right=.974, wspace=.2)
        palette = copy(cm.RdBu_r)
        palette.set_bad('#A7B6BD')
        for i, (axis, title, mat) in enumerate(zip(panels.ravel(), [*NAMES, 'S − R'],
                                           [*matrices, matrices[1] - matrices[0]])):
            limit = 2 if i == 2 else 1
            handle = axis.imshow(mat, origin='lower', cmap=palette, vmin=-limit, vmax=limit, interpolation='none')
            axis.set_title(title)
            for direction in (axis.xaxis, axis.yaxis):
                direction.set_ticks((edges[1:] + edges[:-1] - 1) / 2)
                direction.set_ticklabels(['B', 'C', 'D', 'L'])
            p = axis.get_position()
            fig.colorbar(handle, cax=fig.add_axes([p.x0, .14, p.width, .024]), orientation='horizontal')
        publish(fig, 'dccm', 'Each member uses its own time mean. L contains the full ligand centre of mass and 26 heavy atoms in R reference order.')
        fig, panels = page('Correlated motions and sampling sensitivity', 2, 2, 8.5)
        seq = np.arange(1, 480)
        for j, n in enumerate(NAMES):
            panels[0, 0].plot(seq, matrices[j][:479, 479], color=members[j], label=n, lw=1.1)
            blocks = csvrows(root / n / 'blocks.csv')
            bottom = np.zeros(4)
            ax = panels[1, j]
            for k, hue in enumerate(hues, 1):
                values = np.array([float(r['cluster_%d_pct' % k]) for r in blocks])
                ax.bar(np.arange(4), values, bottom=bottom, width=.73, color=hue, label=str(k))
                bottom += values
            ax.set_xticks(range(4))
            ax.set_xticklabels(['20–40', '40–60', '60–80', '80–100'])
            ax.set(ylim=(0, 100), ylabel='Occupancy / %', xlabel='Production time / ns', title=n)
        ax = panels[0, 0]
        for site in ['B:173', 'C:46', 'D:91']:
            p = labels.index(site) + 1
            ax.text(p, .98, site, ha='center', va='top', fontsize=8)
        ax.set(ylim=(-1., 1.), title='Protein Cα vs. ligand COM', xlabel='Cα row in residues.csv', ylabel='DCCM')
        ax.legend(loc='lower left', frameon=False, ncol=2, fontsize=8)
        sensitivity = csvrows(root / 'cluster-sensitivity.csv')
        panels[0, 1].plot([int(r['k']) for r in sensitivity],
                          [float(r['mean_silhouette']) for r in sensitivity], 'o-', color=ink)
        panels[0, 1].set(xticks=range(2, 7), title='Cluster sensitivity', ylabel='Mean silhouette', xlabel='K')
        handles, labels = panels[1, 1].get_legend_handles_labels()
        fig.legend(handles, labels, loc='lower right', ncol=4, frameon=False, fontsize=9)
        publish(fig, 'sampling', 'Each member contributes four consecutive blocks from one trajectory.')


def verify(root, contexts=None):
    root = Path(root)
    record = read(root / 'manifest.json')
    require(record['schema'] == SCHEMA and tuple(record['members']) == NAMES and
            record['files'] == signatures(root), 'Changed mode-analysis outputs')
    opts = SimpleNamespace(**record['options'])
    with np.load(root / 'basis.npz', allow_pickle=False) as data:
        basis = {k: data[k] for k in data.files}
    axes, scores = basis['axes'], basis['scores_A']
    require(scores.shape[:2] == (2, 800) and axes.shape == (1437, scores.shape[-1]) and
            np.allclose(axes.T @ axes, np.eye(axes.shape[1]), atol=1.e-8) and
            np.allclose(scores.var((0, 1)), basis['values_A2'][:axes.shape[1]], atol=1.e-10),
            'Invalid pooled PCA')
    centers = np.array([[float(r['PC1_A']), float(r['PC2_A'])] for r in csvrows(root / 'centers.csv')])
    edges = {}
    representatives = []
    for j, name in enumerate(NAMES):
        folder = root / name
        rows = csvrows(folder / 'projections.csv')
        require(len(rows) == 800 and np.allclose([float(r['relative_ps']) for r in rows],
                np.arange(20100, 100001, 100), atol=1.e-5, rtol=0), 'Bad projection sampling times')
        pts = scores[j, :, :2]
        require(np.array_equal(pts, [[float(r['PC1_A']), float(r['PC2_A'])] for r in rows]),
                'Shared PC projections differ')
        labels = np.array([int(r['cluster']) for r in rows])
        require(np.array_equal(labels, stats.cdist(pts, centers).argmin(1) + 1), 'Bad cluster assignment')
        selected = {}
        for k in range(1, opts.clusters + 1):
            members = np.flatnonzero(labels == k)
            if len(members):
                selected['cluster-%02d' % k] = stats.medoid(pts, members)[0]
        for kind in ('pc', 'site'):
            with np.load(folder / (kind + '-fel.npz'), allow_pickle=False) as surface:
                common = (surface['x_edges'], surface['y_edges'])
                if j:
                    require(np.array_equal(edges[kind], common), 'Different R/S FEL binning')
                edges[kind] = common
                coordinates = pts if kind == 'pc' else np.array(
                    [[float(r['B173_O16_A']), float(r['D91_O16_A'])] for r in rows])
                field, picks = stats.landscape(coordinates, common, opts.temperature_K,
                                               opts.low_kcal, opts.min_hits, opts.max_regions)
                require(all(np.allclose(surface[k], arr, equal_nan=True) for k, arr in field.items()),
                        'Bad landscape counts or low-energy regions')
                selected.update({kind + '-%02d' % p['region']: p['index'] for p in picks})
        with np.load(folder / 'dccm.npz', allow_pickle=False) as f:
            mat = f['correlations']
            valid = f['rmsf_A'] > 1.e-9
            require(mat.shape == (506, 506) and np.allclose(mat, mat.T, equal_nan=True)
                    and np.array_equal(np.isfinite(mat), valid[:, None] & valid)
                    and np.allclose(mat.diagonal()[valid], 1.) and np.nanmax(abs(mat)) <= 1.,
                    'DCCM symmetry, range or undefined pairs changed')
        reps = csvrows(folder / 'representatives.csv')
        representatives.extend(reps)
        require(len(reps) == len(selected) and set(selected) == {r['id'] for r in reps}, 'Missing representative')
        with np.load(folder / 'transforms.npz', allow_pickle=False) as f:
            tr, hashes = f['matrices'], f['whole_sha256']
            require(np.allclose(np.linalg.det(tr[:, :3]), 1., rtol=0, atol=1.e-8) and
                    all(np.array_equal(f[k], [float(r[k]) for r in rows]) for k in INDEX),
                    'Improper rotation or mismatched rows')
        for r in reps:
            i = selected[r['id']]
            require(all(r[k] == value for k, value in rows[i].items()) and r['source_digest'] == hashes[i],
                    'Representative clock or digest differs')
            if contexts is None:
                continue
            c = contexts[name]
            prefix = folder / 'representatives' / r['id']
            y = frames.verify_rep(prefix, c, tr[i], {k: float(r[k]) for k in INDEX}, hashes[i])
            with np.load(prefix.with_suffix('.npz'), allow_pickle=False) as f:
                fit = frames.p.b.fit(f['whole_A'], contexts[NAMES[0]].ref, c.groups['Backbone'])
                require(f['source_box_A'].size == 0 and abs(fit - tr[i]).max() < 1.e-8,
                        'Mixed reference or incorrect box')
            projected = (y[basis['ca_rows'] - 1].ravel() - basis['mean_A']) @ axes
            require(abs(projected - scores[j, i]).max() < 1.e-7, 'Representative projects to wrong PCs')
    require(representatives == csvrows(root / 'representatives.csv'), 'Wrong paired representative index')
    return record


def signatures(root):
    return {p.relative_to(root).as_posix(): sha(p) for p in sorted(root.rglob('*'))
            if p.is_file() and p != root / 'manifest.json'}


def analyze(contexts, streams, out, *, preview=False):
    """Accept replayable streams yielding (index, xyz_A) for all 10001 frames, including t=0."""
    from contacts_live_analysis import check_context
    require(set(contexts) == set(streams) == set(NAMES), 'Need paired R-Pyd and S-Pyd inputs')
    contexts = {n: contexts[n] for n in NAMES}
    for n, c in contexts.items():
        require(n == c.name, 'Incorrect context name')
        check_context(c, preview)
    frames.check_pair(*contexts.values())
    ref = contexts[NAMES[0]].ref
    opts = options()
    out = Path(out)
    require(not out.exists(), 'Use a new modes output directory')
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=str(out.parent), prefix='paired_') as wd:
        root = Path(wd) / 'modes'
        root.mkdir()
        data = {n: collect(c, streams[n], ref, opts, root / n) for n, c in contexts.items()}
        require(all(x['row'] == y['row'] and abs(x['relative_ps'] - y['relative_ps']) < 1.e-5
                    for x, y in zip(data[NAMES[0]].times, data[NAMES[1]].times)), 'R/S sample clocks differ')
        scores, clusters, fields, labels, overview = models.common(root, opts, contexts, data)
        dccm = models.correlations(root, contexts, data, labels)
        members = {}
        all_reps = []
        for j, (n, v) in enumerate(data.items()):
            selected, rows, regions = models.member(root, opts, v, scores[j], clusters[j], fields[n])
            reps = extract(contexts[n], streams[n], opts, v, selected, rows, root / n, preview)
            all_reps.extend(reps)
            occupancy = np.bincount(clusters[j], minlength=opts.clusters + 1)[1:] / len(rows)
            blocks = block_stats(root / n, rows, opts.clusters)
            members[n] = dict(**v.qc, dccm=dccm[n], rep_count=len(reps), region_count=len(regions),
                              cluster_pct=(100 * occupancy).tolist(), blocks=blocks)
        table(root / 'representatives.csv', all_reps)
        plots(root, fields, scores, clusters, overview, opts, preview)
        python = os.environ.get('AGRO_PYMOL_PYTHON')
        view284.build(root, root / 'pymol', Path(python) if python else None, render_all=True)
        result = dict(schema=SCHEMA, preview=preview, mode='synthetic' if preview else 'production',
                      common_reference='R-Pyd production start', fits='unweighted protein backbone',
                      options=vars(opts), overview=overview, members=members,
                      pymol='rendered' if python else 'script', physical_restart=False, files=signatures(root))
        save(root / 'manifest.json', result)
        verify(root, contexts)
        root.rename(out)
    return result

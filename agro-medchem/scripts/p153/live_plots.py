"""Headless, matched-camera plots of the actual Multiwfn grids and surface quadrature."""
import argparse
import csv
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib import colors
from matplotlib.ticker import AutoMinorLocator
import numpy as np
from PIL import Image, ImageDraw
from scipy.spatial import cKDTree
try:
    from skimage.measure import marching_cubes_lewiner as marching_cubes
except ImportError:
    from skimage.measure import marching_cubes

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'p152'))
from mw import save, read, require, sha
from gaussian_read import BOHR
from fd_states import frame
from stereo_map import from_coordinates
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'p15'))
from p15.electronic import grid

INK = '#172F43'
GRAY = '#546877'
ESP = plt.get_cmap('RdBu')
NAMES = {'f_plus': r'$f^+$', 'f_minus': r'$f^-$', 'f_zero': r'$f^0$', 'DD': r'$\Delta f = f^+ - f^-$'}
TITLES = {'frozen': 'Frozen orbitals', 'ow': 'Orbital weighted', 'fd': 'Finite differences'}
plt.rcParams.update({'font.size': 10, 'axes.labelcolor': INK, 'text.color': INK,
                     'axes.edgecolor': GRAY, 'axes.titleweight': 'bold',
                     'axes.spines.right': False, 'axes.spines.top': False,
                     'xtick.color': GRAY, 'ytick.color': GRAY, 'pdf.fonttype': 42})


def numeric_y(ax):
    ax.grid(False, which='both')
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.tick_params(axis='y', which='major', length=4, width=1, direction='out')
    ax.tick_params(axis='y', which='minor', length=2, width=1, direction='out')


def rows(file):
    with file.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def geometry(path, ref):
    head, data = grid(path)
    centers = [r.split() for r in head[6:]]
    order = [int(r[0]) for r in centers]
    coords = np.array([r[2:5] for r in centers], float) * BOHR
    transform = frame(ref['atomic_numbers'], ref['xyz_A'], order, coords)
    axes = np.array([line.split() for line in head[3:6]], float)
    origin = np.array(head[2].split()[1:4], float)
    require(np.isfinite(data).all(), 'Non-finite cube data')
    return data.reshape(tuple(axes[:, 0].astype(int))), origin, axes[:, 1:4], transform


def mesh(path, ref, view, surface=None):
    # Native grid -> native coordinates -> common gas frame. Never fit by an improper rotation.
    data, origin, axes, transform = geometry(path, ref)
    rotation = np.array(transform['rotation'])
    shift = np.array(transform['shift_A'])
    if surface:
        values = np.loadtxt(path.parent / 'point-values.txt', ndmin=1)
        points = np.loadtxt(path.parent / 'vtx.txt', skiprows=1, ndmin=2)[:, :3] * BOHR
        require(len(values) == len(points) == surface['point_count'], 'ESP surface point mismatch')
        tree = cKDTree(points)
    combined = []
    for sign, colour in ((1, 'positive'), (-1, 'negative')):
        level = sign * view['level']
        if sign < 0 and not view['signed'] or not data.min() < level < data.max():
            continue
        vert, tri, normals, _ = marching_cubes(data, level=level, allow_degenerate=False)
        native = (origin + vert @ axes) * BOHR
        pos = (native - shift) @ rotation.T
        face = pos[tri]
        light = normals @ np.linalg.inv(axes).T @ rotation.T
        light /= np.maximum(1.e-10, np.linalg.norm(light, axis=1, keepdims=True))
        diffuse = np.clip(light * sign @ np.array([-.32, .44, .84]), 0, 1)
        if surface:
            # ESP.cub is deliberately defined near the surface only. Interpolate the actual
            # surface quadrature values, not the zero-filled volume outside this domain.
            distances, ids = tree.query(native, k=4)
            require(np.max(distances[:, 0]) < .4, 'ESP vertices and density isosurface disagree')
            weights = 1 / np.maximum(1.e-6, distances) ** 2
            samples = (values[ids] * weights).sum(axis=1) / weights.sum(axis=1)
            rgb = ESP(colors.Normalize(*surface['limits'])(samples))[:, :3]
            rgb = rgb * (.88 + .12 * diffuse[:, None])
        else:
            rgb = np.array(colors.to_rgb(view[colour])) * (.69 + .31 * diffuse[:, None])
            rgb += .24 * diffuse[:, None] ** 9
        rgb = np.clip(rgb[tri].mean(axis=1) * 255, 0, 255).astype(np.uint8)
        combined.append((face, rgb))
    require(combined, 'No surface at requested isovalue')
    return tuple(np.concatenate(part) for part in zip(*combined))


def layers(root, ref, modes=('fields', 'fd', 'esp')):
    records = {}
    for stage in modes:
        if stage == 'esp':
            for phase in ('gas', 'water'):
                folder = root / 'esp/analysis' / ('esp-' + phase)
                surface = read(folder / 'esp.json')
                view = dict(level=surface['density_iso_au'], signed=False, surface=surface)
                records['esp/' + phase] = (mesh(folder / 'density.cub', ref, view, surface), view)
            continue
        folder = root / stage
        views = read(folder / 'visualization.json')['views']
        for view in views:
            key = view['key'].split('/', 1)[1]
            if view['phase'] == 'gas' and (key in ('HOMO', 'LUMO') or '/' in key):
                records[key] = (mesh(folder / view['cube'], ref, view), view)
    return records


def framework(ref):
    """A ball-and-stick mesh in the reference wavefunction frame, with no coordinate edits."""
    xyz = np.array(ref['xyz_A'])
    z = ref['atomic_numbers']
    mol = from_coordinates(z, xyz)
    colour = {1: '#EFF2F4', 6: '#586675', 7: '#3481F6', 8: '#F24235',
              9: '#79DACD', 15: '#F48E43', 16: '#FFD12B', 17: '#46C44F', 35: '#A93322'}
    faces, shades = [], []
    def strip(points, normals, hue):
        n, m = points.shape[:2]
        base = np.arange((n-1)*m).reshape(-1, m)
        nxt = np.roll(base, -1, axis=1)
        tri = np.concatenate([np.stack(t, -1).reshape(-1, 3)
                              for t in ((base, nxt, nxt+m), (base, nxt+m, base+m))])
        faces.append(points.reshape(-1, 3)[tri])
        cosine = np.clip(normals.reshape(-1, 3) @ np.array([-.32, .44, .84]), 0, 1)
        rgb = np.array(colors.to_rgb(hue)) * (.55 + .45 * cosine[:, None]) + .23 * cosine[:, None]**8
        shades.append(np.clip(rgb[tri].mean(axis=1) * 255, 0, 255).astype(np.uint8))
    theta = 2 * np.pi * np.arange(16) / 16
    phi = np.linspace(-np.pi/2, np.pi/2, 11)[:, None]
    unit = np.stack([np.cos(phi)*np.cos(theta), np.cos(phi)*np.sin(theta),
                     np.sin(phi)*np.ones_like(theta)], axis=-1)
    for point, elem in zip(xyz, z):
        radius = .135 if elem == 1 else .235 if elem > 10 else .205
        strip(point + unit * radius, unit, colour.get(elem, '#B885D9'))
    for bond in mol.GetBonds():
        a, b = xyz[bond.GetBeginAtomIdx()], xyz[bond.GetEndAtomIdx()]
        axis = (a - b) / np.linalg.norm(a - b)
        u = np.cross(axis, np.eye(3)[np.argmin(np.abs(axis))])
        u /= np.linalg.norm(u)
        v = np.cross(axis, u)
        ring = np.outer(np.cos(theta), u) + np.outer(np.sin(theta), v)
        centers = np.linspace(a, b, 10)[:, None, :]
        strip(centers + .07 * ring, np.tile(ring, (len(centers), 1, 1)), '#8B98A4')
    return np.concatenate(faces), np.concatenate(shades)


def render(records, out, ref):
    # Orthographic painter's algorithm at 2x resolution. All panels use the exact same limits.
    size = 1600
    atoms, hues = framework(ref)
    shapes = [part[0] for part, _ in records.values()] + [atoms]
    lo = np.min([faces.min(axis=(0, 1)) for faces in shapes], axis=0)
    hi = np.max([faces.max(axis=(0, 1)) for faces in shapes], axis=0)
    center = (lo + hi) / 2
    span = float(np.max((hi - lo)[:2]) * 1.10)
    require(np.isfinite(span) and span > 0, 'Invalid camera extent')
    images = {}
    def project(faces, rgb):
        image = Image.new('RGB', (size, size), 'white')
        draw = ImageDraw.Draw(image)
        pix = np.rint((faces[:, :, :2] - center[:2]) * [size / span, -size / span] + size / 2).astype(int)
        order = faces[:, :, 2].mean(axis=1).argsort()
        for points, colour in zip(pix[order].reshape(-1, 6).tolist(), rgb[order].tolist()):
            draw.polygon(points, fill=tuple(colour))
        return image
    molecule = project(atoms, hues)
    for key, ((faces, rgb), view) in records.items():
        if key.startswith('esp/'):
            image = project(faces, rgb)
        else:
            scene = project(np.concatenate([faces, atoms]), np.concatenate([rgb, hues]))
            image = Image.blend(molecule, scene, .72)
        image = image.resize((size // 2, size // 2), Image.Resampling.LANCZOS if hasattr(Image, 'Resampling')
                             else Image.LANCZOS)
        image.save(out / (key.replace('/', '_') + '.png'))
        images[key] = np.asarray(image)
    return images, dict(frame='gas, orthographic, +Z toward viewer', spread_A=span,
                        center_A=center.tolist(), panels={k: v for k, (_, v) in records.items()})


def emit(fig, out, key):
    for ext in ('png', 'pdf'):
        fig.savefig(out / (key + '.' + ext), dpi=240, facecolor='white', bbox_inches='tight', pad_inches=.15)
    plt.close(fig)


def pic(ax, image):
    ax.imshow(image)
    ax.set_axis_off()


def legend(ax, view):
    label = f"{view['level']:.4g} a.u."
    ax.text(.49, .02, '+ ' + label, ha='right', va='center',
            color=view['positive'], fontsize=9, transform=ax.transAxes)
    if view['signed'] and view['low'] < -view['level']:
        ax.text(.51, .02, '− ' + label, ha='left', va='center',
                color=view['negative'], fontsize=9, transform=ax.transAxes)


def frontier(ref, images, camera, title, out):
    sp = ref['spectrum']
    fig, axes = plt.subplots(1, 2, figsize=(8.8, 5.1))
    fig.suptitle(f"{title}   •   Frontier orbitals in vacuum", weight='bold', fontsize=15)
    fig.text(.5, .89, f"{ref['method']}/{ref['basis']}     |     Orbital gap  {sp['gap_eV']:.4f} eV",
             ha='center', color=GRAY)
    for key, ax in zip(('HOMO', 'LUMO'), axes):
        pic(ax, images[key])
        ax.set_title(f"{key}   #{sp[key]}     {sp[key + '_eV']:.4f} eV")
        legend(ax, camera['panels'][key])
    fig.subplots_adjust(left=.03, right=.97, wspace=.08, top=.78, bottom=.04)
    emit(fig, out, 'frontier')


def fukui(images, camera, title, out, methods=tuple(TITLES)):
    fig, axes = plt.subplots(len(methods), 4, figsize=(12.8, 3.35 * len(methods) + 1), squeeze=False)
    fig.suptitle(title + '   •   Fukui functions and dual descriptor in vacuum', weight='bold', fontsize=15)
    for row, method in enumerate(methods):
        for col, (field, caption) in enumerate(NAMES.items()):
            ax = axes[row, col]
            key = method + '/' + field
            pic(ax, images[key])
            if row == 0:
                ax.set_title(caption, fontsize=13)
            if col == 0:
                ax.text(-.03, .5, TITLES[method], rotation=90, weight='bold', ha='right', va='center',
                        transform=ax.transAxes)
            legend(ax, camera['panels'][key])
    fig.subplots_adjust(left=.055, right=.99, wspace=.03, hspace=.07, top=1 - .94 / fig.get_figheight(), bottom=.02)
    emit(fig, out, 'fukui')


def esp(root, images, camera, title, out):
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 8), gridspec_kw={'width_ratios': [1, 1.3]})
    fig.suptitle(title + '   •   Molecular electrostatic potential', weight='bold', fontsize=15)
    for (ax, chart), phase, caption in zip(axes, ('gas', 'water'), ('Vacuum', 'Water (SMD)')):
        key = 'esp/' + phase
        data = camera['panels'][key]['surface']
        hist = rows(root / 'esp/analysis' / ('esp-' + phase) / 'histogram.csv')
        norm = colors.Normalize(*data['limits'])
        pic(ax, images[key])
        ax.set_title(caption + r'   •   $\rho = 0.001$ a.u.')
        fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=ESP), ax=ax, fraction=.045, pad=.02)
        unit = data['unit']
        x = np.array([float(r['center']) for r in hist])
        y = [float(r['area_percent']) for r in hist]
        chart.bar(x, y, width=.94 * np.diff(x)[0], color=ESP(norm(x)), edgecolor='#9CAAB7', lw=.35)
        chart.set_xlim(*data['limits'])
        chart.set_xlabel('Surface potential (' + unit + ')')
        chart.set_ylabel('Surface area (%)')
        numeric_y(chart)
        chart.set_title(f"Min  {data['min']['value']:.2f}     Max  {data['max']['value']:.2f}   {unit}", fontsize=11)
    fig.subplots_adjust(left=.025, right=.975, bottom=.08, top=.86, hspace=.45, wspace=.27)
    emit(fig, out, 'surface')


def atomic(root, title, out, methods=tuple(TITLES)):
    trace = rows(root / 'charges/analysis/trace.csv')
    parent = [r for r in trace if r['molecule'] == title]
    labels = [r['element'] + r['reference_row'] for r in parent]
    x = np.arange(len(parent))
    require([int(r['reference_row']) for r in parent] == (x + 1).tolist(), 'Noncanonical reference charge rows')
    fig, axes = plt.subplots(2, 1, figsize=(max(8., .315 * len(x)), 6.6), sharex=True)
    fig.suptitle(title + '   •   Charges and condensed dual descriptors', weight='bold', fontsize=15)
    for column, colour, label, marker in (('gas_e', '#1B7599', 'Gas RESP', 'o'),
                                         ('water_e', '#DC7C33', 'Water RESP', '^'),
                                         ('resp2_e', INK, 'RESP2(0.5)', 'x')):
        axes[0].scatter(x, [float(r[column]) for r in parent], marker=marker, s=22, label=label,
                        color=colour, zorder=3)
    axes[0].set_ylabel('Partial charge (e)')
    approx = rows(root / 'condensed/parameters.csv')
    for i, method in enumerate(methods):
        label = TITLES[method]
        data = (rows(root / 'fd/fd-atoms.csv') if method == 'fd' else
                [r for r in approx if r['phase'] == 'gas' and r['method'] == method])
        require([r['atom'] for r in data] == labels, 'Inconsistent reference IDs in ' + method)
        axes[1].bar(x + (i - (len(methods)-1)/2) * .26, [float(r['DD']) for r in data], width=.25, label=label,
                    color=('#306CA5', '#E59140', '#0E806E')[i])
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(labels, rotation=90, fontsize=9)
    axes[1].set_xlabel('Reference atom (original row)')
    axes[1].set_ylabel(r'Hirshfeld $\Delta f$')
    for ax in axes:
        ax.set_xlim(-.75, len(x) - .25)
        ax.legend(loc='lower center', bbox_to_anchor=(.5, 1.02), ncol=3, frameon=False)
        numeric_y(ax)
    fig.subplots_adjust(top=.82, left=.095, bottom=.15, right=.98, hspace=.4)
    emit(fig, out, 'atomic')


def main(root, out, neutral_only=False):
    data = read(root / 'fields/analysis.json')
    ref = data['phases']['gas']
    title = data['molecule']
    methods = ('frozen','ow') if neutral_only else tuple(TITLES)
    stages = ('fields','esp') if neutral_only else ('fields','fd','esp')
    for stage in (*stages,'condensed','charges'):
        receipt = root / (stage+'.done.json')
        if receipt.exists() or neutral_only:
            entries = read(receipt)['files']
            require(entries and all(sha(root/stage/k)==v for k,v in entries.items()),
                    'Changed or missing '+stage+' artifacts')
    if not neutral_only:
        audit = read(root / 'fd/import.json')
        require(any(x['sha256'] == ref['wave_sha256'] for x in audit['states']['N']['files']),
                'Different FD reference')
    release = read(root / 'charges-ready.json')
    for phase in ('gas','water'):
        wave = release['audit']['phases'][phase]['wave_sha256']
        require(read(root/'esp/analysis'/('esp-'+phase)/'esp.json')['source_sha256']==wave,
                'Mismatched ESP and RESP wavefunctions')
    require(ref['wave_sha256']==release['audit']['phases']['gas']['wave_sha256']
            ==read(root/'condensed/condensed.json')['phases']['gas']['wave_sha256'],
            'Use the same neutral wavefunction for all gas views')
    records = layers(root, ref, stages)
    out.mkdir(parents=True)
    images, camera = render(records, out, ref)
    save(out / 'camera.json', camera)
    frontier(ref, images, camera, title, out)
    fukui(images, camera, title, out, methods)
    esp(root, images, camera, title, out)
    atomic(root, title, out, methods)
    save(out / 'manifest.json', dict(reference=title, wave_sha256=ref['wave_sha256'], methods=methods,
         backend='skimage marching cubes, orthographic projection, Matplotlib Agg',
         views=sorted(images), files={p.name: sha(p) for p in sorted(out.iterdir()) if p.is_file()}))
    print(len(images), 'matched views and four plot sheets in', out)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--neutral-only', action='store_true', help='Plot verified neutral results independently of FD ions')
    args = parser.parse_args()
    main(args.root, args.out, args.neutral_only)

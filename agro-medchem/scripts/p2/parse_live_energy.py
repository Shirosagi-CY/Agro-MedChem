"""Read one gmx_MMPBSA 1.7.1 single-trajectory block. No solver is launched."""
import csv
from itertools import permutations
import json
from pathlib import Path
import re

import numpy as np


TITLES = {'PB': 'Poisson Boltzmann', 'GB': 'Generalized Born'}
GAS = ('BOND', 'ANGLE', 'DIHED', 'VDWAALS', 'EEL', '1-4 VDW', '1-4 EEL')
SOLV = {'PB': ('EPB', 'ENPOLAR', 'EDISPER'), 'GB': ('EGB', 'ESURF')}
GROUPS = ('Complex', 'Receptor', 'Ligand', 'Delta')
PARTS = ('Total Decomposition Contribution (TDC)', 'Sidechain Decomposition Contribution (SDC)',
         'Backbone Decomposition Contribution (BDC)')
COLUMNS = ('Frame #', 'Residue', 'Internal', 'van der Waals', 'Electrostatic',
           'Polar Solvation', 'Non-Polar Solv.', 'TOTAL')
FAILURE = re.compile(r'(?im)failed to converge|not converg|convergence (?:failure|failed|not achieved|not obtained)|'
                     r'PB bomb|sander bomb|iteration limit exceeded|maximum number of iterations reached|'
                     r'fatal error|^\s*\[ERROR\s*\]')


def require(ok, message):
    if not ok:
        raise ValueError(message)


def near(a, b, tolerance, message):
    delta = np.abs(a - b)
    if not np.all(delta <= tolerance + 1.e-8):
        pos = np.unravel_index(int(np.argmax(delta)), delta.shape)
        raise ValueError(f'{message}, max deviation {float(delta[pos]):g} at zero-based index {pos}')


def parse_namelist(path):
    content = path.read_text(encoding='utf-8-sig')
    blocks = {}
    for name, text in re.findall(r'(?ms)^\s*&(\w+)\b(.*?)^\s*/\s*$', content):
        name = name.lower()
        require(name not in blocks, 'Duplicate namelist group in ' + path.name)
        block = {}
        for item in text.split(','):
            if not item.strip():
                continue
            key, sep, val = item.strip().lower().partition('=')
            key = key.strip()
            require(sep and key not in block, 'Invalid or duplicate control in ' + path.name)
            block[key] = val.strip().strip('"\'')
        blocks[name] = block
    return blocks, content


def controls(block, **expected):
    for key, val in expected.items():
        require(key in block and (block[key] == val if isinstance(val, str) else float(block[key]) == val),
                'Unexpected or missing solver setting ' + key)


def memberships(text):
    result = {}
    for line in text.splitlines():
        tokens = line.split()
        if not tokens or tokens[0] not in ('RES', 'RRES', 'LRES'):
            continue
        pairs = list(map(int, tokens[1:]))
        if len(pairs) == 1:
            pairs *= 2
        require(len(pairs) >= 2 and len(pairs) % 2 == 0, 'Malformed decomposition residue mask')
        for a, b in zip(pairs[::2], pairs[1::2]):
            require(1 <= a <= b <= 480, 'Out-of-range decomposition mask')
            result.setdefault(tokens[0], []).extend(range(a, b+1))
    return result


def settings(folder, model, count, sites):
    inputs, _ = parse_namelist(folder / 'model.in')
    require(inputs.keys() == {'general', model.lower(), 'decomp'}, 'Wrong model or entropy method')
    controls(inputs['general'], startframe=1, endframe=count, interval=1, temperature=300.,
             pbradii=5 if model == 'PB' else 3)
    controls(inputs['decomp'], idecomp=2, dec_verbose=1, print_res='all')
    if model == 'PB':
        controls(inputs['pb'], ipb=2, inp=1, radiopt=0, istrng=.154, indi=1., exdi=78.5)
    else:
        controls(inputs['gb'], igb=5, saltcon=.154, intdiel=1., extdiel=78.5)
    all_ids = list(range(1, len(sites)+1))
    groups = {}
    for suffix in ('com', 'rec', 'lig'):
        path = folder / ('_GMXMMPBSA_' + model.lower() + '_decomp_' + suffix + '.mdin')
        blocks, text = parse_namelist(path)
        expected = {'cntrl', 'pb'} if model == 'PB' else {'cntrl'}
        require(blocks.keys() == expected, 'Wrong effective solvent namelist in ' + path.name)
        cntrl = blocks['cntrl']
        controls(cntrl, ntb=0, imin=5, idecomp=2, dec_verbose=1)
        if model == 'PB':
            controls(cntrl, ipb=2, inp=1)
            controls(blocks['pb'], epsout=78.5, radiopt=0, istrng=154., sprob=1.4,
                     cavity_surften=.005, cavity_offset=0.)
            require(float(blocks['pb'].get('epsin', 1)) == 1 and 'igb' not in cntrl,
                    'Unexpected effective PB dielectric or GB controls')
        else:
            controls(cntrl, igb=5, saltcon=.154, gbsa=2, surften=.0072)
            require(float(cntrl.get('intdiel', 1)) == 1 and float(cntrl.get('extdiel', 78.5)) == 78.5
                    and 'ipb' not in cntrl, 'Unexpected effective GB dielectric or PB controls')
        masks = memberships(text)
        if suffix == 'com':
            rec, lig = masks.get('RRES', []), masks.get('LRES', [])
            require(rec and lig and rec + lig == all_ids and masks.get('RES') == all_ids,
                    'Invalid complex receptor/ligand masks or incomplete print_res')
            groups = {'R': rec, 'L': lig}
        else:
            prefix = 'R' if suffix == 'rec' else 'L'
            local = list(range(1, len(groups[prefix])+1))
            require(masks == {prefix + 'RES': local, 'RES': local}, 'Invalid isolated ' + suffix + ' residue mask')
    if len(sites) == 480:
        order = [f'{ch}:{i}' for ch, a, b in [('B', 9, 247), ('C', 6, 143), ('D', 35, 136), ('L', 1, 1)]
                 for i in range(a, b+1)]
        require([sites[i][0] for i in all_ids] == order and groups['L'] == [480]
                and all(sites[i][1] == name for i, name in [(165, 'TRP'), (280, 'ARG'),
                                                            (434, 'TYR'), (480, 'LIG')]),
                'Wrong B/C/D or ligand residue crosswalk')
    elif len(sites) == 6:
        require(groups == {'R': [1, 2, 3], 'L': [4, 5, 6]}, 'Invalid micro-system masks')
    if any(key.startswith('L:') for key, _ in sites.values()):
        require([i for i in all_ids if sites[i][0].startswith('L:')] == groups['L'],
                'Ligand site crosswalk differs from MDIN')
    return groups


def check_evidence(folder, model, count, groups):
    text = (folder / 'summary.dat').read_text(encoding='utf-8-sig')
    log = (folder / 'engine.log').read_text(encoding='utf-8-sig', errors='replace')
    require('gmx_MMPBSA Version=1.7.1 ' in text and '|All units are reported in kcal/mol' in text
            and '|Using temperature = 300.00 K' in text and
            f'Calculations performed using {count} complex frames' in text and
            text.splitlines().count(TITLES[model].upper() + ':') == 1, 'Unexpected summary version, units or model')
    for group, key in [('Receptor', 'R'), ('Ligand', 'L')]:
        masks = re.findall(r'(?m)^\|' + group + r' mask:\s*":([0-9,-]+)"\s*$', text)
        require(len(masks) == 1, 'Missing or repeated ' + group + ' mask')
        ids = []
        for item in masks[0].split(','):
            a, _, b = item.partition('-')
            a, b = int(a), int(b or a)
            require(1 <= a <= b <= 480, 'Invalid summary residue mask')
            ids.extend(range(a, b+1))
        require(ids == groups[key], 'Summary mask does not match MDIN for ' + group)
    radius = 'mbondi_pb2' if model == 'PB' else 'mbondi2'
    require(all(re.findall('Radii for ' + key + r':\s*(\S+)', log) == [radius]
                for key in ('complex', 'receptor', 'ligand')), 'Wrong effective PB/GB atomic radii')
    require(re.findall(r'(\d+) frames? (?:were|was) prepared by cpptraj', log) == [str(count)]
            and re.findall(r'Beginning (PB|GB) calculations', log) == [model]
            and re.findall(r'Run completed with (\d+) errors?', log) == ['0']
            and 'Finalized...' in log and not FAILURE.search(log), 'Failed, inconsistent or unconverged calculation')
    for path in folder.glob('_GMXMMPBSA_*mdout*'):
        if path.is_file():
            with path.open(encoding='utf8', errors='replace') as stream:
                require(not any(FAILURE.search(line) for line in stream),
                        'Unconverged solver evidence in ' + path.name)
    return text


def lines(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        for row in csv.reader(stream, strict=True):
            if row and any(x.strip() for x in row):
                yield tuple(x.strip() for x in row)


def expect(reader, header):
    require(next(reader, None) == header, 'Missing or unexpected table heading ' + str(header))


def read_terms(folder, model, count, summary):
    stream = lines(folder / 'raw-terms.csv')
    terms = GAS + SOLV[model] + ('GGAS', 'GSOLV', 'TOTAL')
    expect(stream, (TITLES[model].upper() + ':',))
    values = np.empty((4, count, len(terms)))
    for j, group in enumerate(GROUPS):
        expect(stream, (group + ' Energy Terms',))
        expect(stream, ('Frame #', *terms))
        for i in range(count):
            row = next(stream, ())
            require(len(row) == len(terms)+1 and row[0] == str(i+1), 'Wrong frame sequence for ' + group)
            values[j, i] = row[1:]
    require(next(stream, None) is None and np.isfinite(values).all(), 'Non-finite or extra energy rows')
    # The raw CSV rounds each operand independently to 0.01 kcal/mol.
    near(values[:, :, :7].sum(-1), values[:, :, -3], .04, 'GGAS component sum')
    near(values[:, :, 7:-3].sum(-1), values[:, :, -2], .005*(len(SOLV[model])+1), 'Solvent component sum')
    near(values[:, :, -3:-1].sum(-1), values[:, :, -1], .015, 'Gas and solvent total')
    near(values[0]-values[1]-values[2], values[3], .02, 'COM minus REC minus LIG mismatch')
    near(values[3][:, [0, 1, 2, 5, 6]], 0., .005, 'Internal or 1-4 terms did not cancel')
    if model == 'PB':
        near(values[:, :, 9], 0., .005, 'Unexpected PB dispersion with inp=1')
    for i, key in enumerate(terms):
        avgs = re.findall(r'(?m)^Δ' + re.escape(key) + r'\s+(\S+)', summary)
        require(len(avgs) == 1 and abs(float(avgs[0]) - values[3, :, i].mean()) <= .01000001,
                'Summary delta disagrees with raw frame data for ' + key)
    return values


def compatible(raw, expected, terminal):
    # Respect specific tautomer labels if both sides carry one. Generic PDB names
    # and terminal prefixes are display aliases only, never changes to protonation.
    aliases = {'HSD': 'HID', 'HSE': 'HIE', 'HSP': 'HIP'}
    def normalize(value):
        if len(value) == 4 and value[0] in terminal:
            value = value[1:]
        return aliases.get(value, value)
    a, b = normalize(raw), normalize(expected)
    if a == b:
        return True
    generic = {'HIS': ('HID', 'HIE', 'HIP'), 'CYS': ('CYX', 'CYM'),
               'GLU': ('GLH',), 'ASP': ('ASH',), 'LYS': ('LYN',)}
    return b in generic.get(a, ()) or a in generic.get(b, ())


def map_labels(labels, sites, groups):
    """Resolve by COM residue ID, or by a unique full-chain correspondence."""
    parsed = {}
    for label in labels:
        match = re.fullmatch(r'([RL]):([A-Za-z0-9]?):([A-Z][A-Z0-9]{1,3}):([1-9]\d*)', label)
        require(match and label not in parsed, 'Duplicate or invalid decomposition identity ' + label)
        role, chain, name, number = match.groups()
        parsed[label] = (role, chain, name, int(number))
    result = {}
    for role, ids in groups.items():
        seen = {k: v for k, v in parsed.items() if v[0] == role}
        require(len(seen) == len(ids), 'Receptor/ligand group labels disagree with MDIN')
        original = {i: sites[i][0].split(':')[0] for i in ids}
        chains = sorted(set(original.values()))
        raw_chains = sorted({row[1] for row in seen.values()})
        require(len(chains) <= 4 and (raw_chains == [''] or
                ('' not in raw_chains and len(chains) == len(raw_chains))),
                'Missing or inconsistent chain identifiers within ' + role)
        numbers = {i: int(sites[i][0].split(':')[1]) for i in ids}
        local = {}
        term = {i: '' for i in ids}
        for chain in chains:
            members = [i for i in ids if original[i] == chain]
            local.update({i: j for j, i in enumerate(members, 1)})
            term[members[0]] += 'N'
            term[members[-1]] += 'C'
        if raw_chains == ['']:
            chain_maps = [dict.fromkeys(chains, '')]
        else:
            # A globally consistent permutation of entire chains is legitimate
            # even if the set of single-letter labels was recycled.
            chain_maps = [dict(zip(chains, perm)) for perm in permutations(raw_chains)]
        candidates = []
        for chain_map in chain_maps:
            for numbering in ({i: i for i in ids}, numbers, local):
                lookup = {}
                for i in ids:
                    lookup.setdefault((chain_map[original[i]], numbering[i]), []).append(i)
                trial = {}
                for label, (_, chain, name, number) in seen.items():
                    choices = [i for i in lookup.get((chain, number), [])
                               if compatible(name, sites[i][1], term[i])]
                    if len(choices) != 1:
                        break
                    trial[label] = choices[0]
                if len(trial) == len(ids) and set(trial.values()) == set(ids) and trial not in candidates:
                    candidates.append(trial)
        require(len(candidates) == 1, 'Ambiguous or inconsistent residue names, chain mapping or numbers for ' + role)
        result.update(candidates[0])
    return result


def read_residues(folder, model, count, sites, groups, values):
    stream = lines(folder / 'raw-residues.csv')
    expect(stream, (TITLES[model] + ' Decomposition Energies',))
    index = None
    all_ids = list(range(1, len(sites)+1))
    sets = [all_ids, groups['R'], groups['L'], all_ids]
    # TDC, SDC and BDC each keep their original, group-specific row indices.
    data = []
    for j, group in enumerate(('Complex:', 'Receptor:', 'Ligand:', 'DELTAS:')):
        expect(stream, (group,))
        ids = sets[j]
        dest = {i: k for k, i in enumerate(ids)}
        block = np.empty((3, count, len(ids), 6))
        for part, heading in enumerate(PARTS):
            expect(stream, (heading,))
            expect(stream, COLUMNS)
            for frame in range(count):
                batch = [next(stream, ()) for _ in ids]
                require(all(len(row) == len(COLUMNS) and row[0] == str(frame+1) for row in batch),
                        f'Incomplete or misordered {group} {heading} frame {frame+1}')
                if index is None:
                    index = map_labels([row[1] for row in batch], sites, groups)
                order = [dest.get(index.get(row[1])) for row in batch]
                require(None not in order and len(set(order)) == len(ids),
                        f'Duplicate, missing or changed residue in {group} frame {frame+1}')
                block[part, frame, order, :] = [row[2:] for row in batch]
        require(np.isfinite(block).all(), 'Non-finite decomposition data')
        near(block[..., :5].sum(-1), block[..., 5], .03, group + ' residue component sum')
        near(block[1] + block[2], block[0], .015, group + ' backbone plus sidechain')
        # idecomp=2 combines 1-4 with VDW and EEL. PB inp=1 may report zero
        # nonpolar decomposition even when ENPOLAR is nonzero in the full table.
        total = block[0].sum(axis=1)
        for k, columns in enumerate(([0, 1, 2], [3, 5], [4, 6], [7])):
            expected = values[j][:, columns].sum(axis=1)
            near(total[:, k], expected, .0055*len(ids)+.005*len(columns)+.001,
                 group + ' decomposition disagrees with total internal, vdW, EEL or polar term')
        data.append(block)
    require(next(stream, None) is None, 'Unexpected trailing decomposition records')
    near(data[0] - np.concatenate(data[1:3], axis=2), data[3], .015, 'Per-residue complex minus isolated term')
    near(data[3][..., 0], 0., .005, 'Per-residue internal energy did not cancel')
    return data[3][0]


def fields(a, b, c, d, total):
    require(abs(a + b + c + d - total) <= .03000001, 'Unclosed normalized energy')
    return dict(vdw=float(a), eel=float(b), polar=float(c), nonpolar=float(d), total=float(total))


def parse(folder, model, times, sites):
    """Return energy and TDC rows with chunk-local frame IDs and the supplied production clock."""
    folder = Path(folder)
    require(model in TITLES, 'Expected PB or GB')
    clock = np.asarray(times, dtype=float)
    require(clock.ndim == 1 and len(clock) and np.isfinite(clock).all() and clock[0] >= 0
            and np.all(np.diff(clock) > 0), 'Invalid relative time vector')
    count = len(clock)
    require(1 < len(sites) <= 480 and set(sites) == set(range(1, len(sites)+1))
            and all(re.fullmatch(r'[A-Za-z0-9]:[1-9]\d*', key) and
                    re.fullmatch(r'[A-Z][A-Z0-9]{1,3}', name) for key, name in sites.values())
            and len({s[0] for s in sites.values()}) == len(sites), 'Invalid COM site crosswalk')
    if len(sites) == 480:
        require(100 <= clock[0] and clock[-1] <= 100000 and np.all(clock % 100 == 0)
                and (count != 40 or np.all(np.diff(clock) == 100)),
                f'Wrong {count}-frame block clock')
    request = folder / 'request.json'
    if request.exists():
        job = json.loads(request.read_text(encoding='utf-8-sig'))
        indices = job['indices']
        # Only archived 20–100 ns jobs may omit the sampling window.
        window = job.get('window', dict(start_excluded_ps=20000, end_ps=100000, interval_ps=100))
        require(type(window) is dict and set(window) == {'start_excluded_ps', 'end_ps', 'interval_ps'}
                and all(type(x) is int for x in window.values()), 'Invalid source window')
        start, end = window['start_excluded_ps'], window['end_ps']
        require(0 <= start and start+1000 <= end <= 100000 and start % 100 == end % 100 == 0
                and window['interval_ps'] == 100, 'Invalid source sampling range')
        require(job['model'] == model and job['input'] == (folder / 'model.in').read_text(encoding='utf-8-sig')
                and len(indices) == count and all(type(i) is int and 0 <= i < (end-start)//100 for i in indices)
                and np.array_equal(clock, [start + 100*(i+1) for i in indices]),
                'Source request disagrees with model, input or production clock')
    groups = settings(folder, model, count, sites)
    summary = check_evidence(folder, model, count, groups)
    values = read_terms(folder, model, count, summary)
    residues = read_residues(folder, model, count, sites, groups, values)
    energies, decomp = [], []
    for i, ps in enumerate(clock):
        ix = dict(frame=i+1, time_ps=float(ps))
        d = values[3, i]
        energies.append(dict(ix, **fields(d[3]+d[5], d[4]+d[6], d[7], d[8:-3].sum(), d[-1])))
        for j, row in enumerate(residues[i], 1):
            site, residue = sites[j]
            decomp.append(dict(ix, site=site, residue=residue, **fields(*row[1:])))
    return energies, decomp

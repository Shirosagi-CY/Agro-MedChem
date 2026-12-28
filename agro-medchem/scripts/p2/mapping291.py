"""Identity and geometry checks for the paired 3ABV BCD synthetic handoff."""
import csv
import gzip
import hashlib
from itertools import groupby
import numpy as np
import frames284 as pair
import motion282 as mo
import prep281 as p
from mw import require
from poses import csvrows

NAMES = pair.NAMES
RANGES = {'B': (9, 247), 'C': (6, 143), 'D': (35, 136), 'L': (1, 1)}
S_SWAPS = ((21, 22), (28, 29), (35, 36), (38, 39))
EXPECTED = {'B:173': ('TRP', 'NE1', 2644), 'C:46': ('ARG', 'CZ', 4511),
            'D:91': ('TYR', 'OH', 6848), 'L:1': ('LIG', 'O16', 7564)}
GROUPS = {'REC_BCD': np.arange(mo.P), 'LIG': np.arange(mo.P, mo.N), 'COM': np.arange(mo.N)}
SHARED = ('system_row', 'dump_index', 'molecule_type', 'local_row', 'chain', 'resid', 'atom',
          'parent_system', 'reference_row')


def reference_rows(name):
    order = list(range(1, 43))
    if name == 'S-Pyd':
        for i, j in S_SWAPS:
            order[i-1], order[j-1] = j, i
    return order


def check_system(d, c):
    # GRO serials can wrap. Only the explicit global row is the identity key.
    total = 0
    with gzip.open(d/'system-map.csv.gz', 'rt', encoding='utf-8-sig', newline='') as fp:
        for total, row in enumerate(csv.DictReader(fp), 1):
            require(int(row['system_row']) == total == int(row['dump_index']) + 1, 'Global map gap')
            if total <= mo.N:
                require(all(row[k] == c.rows[total-1][k] for k in SHARED),
                        'Solute disagrees with system row %d' % total)
            else:
                require(row['molecule_type'] in ('SOL', 'NA', 'CL'), 'Unexpected non-solute block')
    require(total == 114660, 'Incomplete synthetic system map')
    with np.load(d/'solute.npz', allow_pickle=False) as z:
        require(np.array_equal(z['heavy_rows'], c.groups['LIG_Heavy'] + 1), 'Heavy atom order changed')


def crosswalk(d, c):
    check_system(d, c)
    orig = csvrows(d/'original-atoms.csv')
    centers = c.tracker.centers >= mo.P
    signs = p.b.signed(c.dock, c.tracker.quads[centers])
    require(np.all(signs * np.sign(c.tracker.initial[centers]) > .001),
            'Ligand orientations differ from the original all-H pose')
    require([int(v['reference_row']) for v in c.lig] == reference_rows(c.name),
            'Unexpected R/S reference permutation including equivalent atoms')
    require(all(v['reference'] == 'R-Pyd' and not v['resp2_e'] for v in orig)
            and np.max(abs(np.asarray([[float(v[k]) for k in ('x_A', 'y_A', 'z_A')] for v in orig])
                           - c.dock[mo.P:])) < 0.00011, 'Original pose order or reference changed')
    require(all(v['mode'] == 'preview' and not any(v[k] for k in ('resp2_e', 'gas_e', 'water_e'))
                and all(float(v[k]) == 0 for k in ('expanded_e', 'dump_A_e', 'dump_B_e'))
                for v in c.lig), 'Unexpected physical or surrogate charges')
    ids = [int(v['pdb_serial']) for v in c.rows[:mo.P] if v['pdb_serial']]
    require(len(ids) == len(set(ids)) == 3751 and min(ids) > 0, 'Lost or duplicate PDB serial')
    require([(mo.site(v), v['atom']) for v in c.rows[:mo.P] if v['element'] != 'H' and not v['pdb_serial']]
            == [('B:247', 'OC1')], 'Added terminal oxygen identity changed')
    atoms, residues = [], []
    expected_sites = [ch+':'+str(i) for ch, (lo, hi) in RANGES.items() for i in range(lo, hi+1)]
    local = {ch: 0 for ch in RANGES}
    for rid, (site, group) in enumerate(groupby(c.rows, key=mo.site), 1):
        block = list(group)
        ch = block[0]['chain']
        ligand = ch == 'L'
        res = block[0]['residue']
        start = len(atoms)+1
        require(rid <= len(expected_sites) and site == expected_sites[rid-1]
                and all(a['residue'] == res for a in block)
                and len({a['atom'] for a in block}) == len(block)
                and (ligand or {'C', 'CA', 'N'} <= {a['atom'] for a in block}), 'Residue gap or duplicate '+site)
        if site in EXPECTED:
            name, atom, anchor = EXPECTED[site]
            require(name == res and any(a['atom'] == atom and int(a['system_row']) == anchor for a in block),
                    'Missing landmark '+site)
        common = dict(member=c.name, site=site, chain=ch, resid=block[0]['resid'], icode='', residue=res,
                      component='LIG' if ligand else 'REC', planned_com_res=rid,
                      planned_rec_res='' if ligand else rid, planned_lig_res=1 if ligand else '',
                      amber_status='PENDING_CONVERSION')
        residues.append(dict(common, first_system=start, last_system=start+len(block)-1, atoms=len(block),
                             hydrogen_count=sum(a['element'] == 'H' for a in block),
                             in_pocket=int(site in c.status['pocket']), landmark=EXPECTED.get(site, ('', ''))[1]))
        for a in block:
            i = len(atoms)+1
            local[ch] += 1
            j = local[ch]
            require(int(a['system_row']) == i == int(a['dump_index'])+1 and int(a['local_row']) == j
                    and a['molecule_type'] == ('LIG' if ligand else 'Protein_chain_'+ch)
                    and bool(a['parent_system']) == (a['element'] == 'H' or i == 3835),
                    'Local identity mismatch %d' % i)
            if i == 3835:
                require(a['parent_system'] == '3834' and 3833 in c.adj[i-1] and
                        c.rows[3833]['atom'] == 'C', 'B:247 terminal OC1 parent changed')
            v = orig[j-1] if ligand else {}
            if ligand:
                r = c.lig[j-1]
                require(all(a[k] == r[k] for k in ('atom', 'element', 'reference_row', 'parent_system'))
                        and r['element'] == c.mol.GetAtomWithIdx(j-1).GetSymbol()
                        and r['itp_row'] == a['local_row'] and not a['pdb_serial'], 'Ligand row mismatch')
            else:
                require(not a['reference_row'], 'Unexpected protein quantum reference')
            origin = 'DOCKING' if ligand else ('PDB' if a['pdb_serial'] else
                                               ('ADDED_H' if a['element'] == 'H' else 'TERMINAL_O'))
            atoms.append(dict(common, atom=a['atom'], element=a['element'], pdb_serial=a['pdb_serial'],
                              origin=origin, source_row=v.get('source_row', ''), source_id=v.get('source_id', ''),
                              itp_row=j, system_row=i, dump_index=i-1, trajectory_index=i-1,
                              planned_com_atom=i, planned_rec_atom='' if ligand else i,
                              planned_lig_atom=j if ligand else '', parent_system=a['parent_system'],
                              parent_atom=c.rows[int(a['parent_system'])-1]['atom'] if a['parent_system'] else '',
                              reference_row=a['reference_row'], reference_parent=c.lig[j-1]['reference_parent'] if ligand else '',
                              gromacs_type=a['atom_type'], mass_Da=a['mass_Da'],
                              ligand_charge_source='ZERO_PLACEHOLDER' if ligand else '', resp2_e=''))
    require(tuple(local.values()) == p.g.SIZES and len(residues) == 480, 'Invalid component sizes')
    return atoms, residues


def check_clock(doc):
    q = doc['clock']
    step = q['intervals_steps']['nstxout-compressed']
    require(q['dt_ps'] == .002 and step > 0 and q['xtc_intervals'] > 0
            and q['initial_step'] + step*q['xtc_intervals'] == q['target_step']
            and q['target_step'] - q['initial_step'] == q['planned_steps']
            and abs(q['duration_ns']*1000 - q['planned_steps']*q['dt_ps']) < 1e-6
            and all(abs(q[k+'_time_ps'] - (q['tinit'] + q[k+'_step']*q['dt_ps'])) < 1e-6
                    for k in ('initial', 'target')), 'Inconsistent production clock')
    require(len({doc['members'][n]['task'] for n in NAMES}) == 2, 'Duplicated task')
    for n in NAMES:
        r = doc['members'][n]
        require(set(r['origin']) == {'index.csv.gz', 'solute.npz', 'atoms.csv', 'original-atoms.csv',
                                    'original-pose.sdf', 'system-map.csv.gz'}
                and r['orientation_checks'] == r['identity']['orientation_count'] == 1545
                and r['constrained_hydrogens'] == r['identity']['parents'] == 3812
                and r['bonds'] == 7679, 'Missing identity evidence')
        require(r['upstream'] == 'TEST_COMPLETE' and r['physical_restart'] is False
                and r['analysis_ready'] is False and r['synthetic_analysis'] is True,
                'Expected a complete synthetic handoff')
        if r['recovery']:
            rec = r['recovery']
            require(rec['source_part'] == 2 and rec['new_part'] == 3
                    and q['initial_step'] < rec['checkpoint_step'] < q['target_step']
                    and rec['target_step'] == q['target_step'], 'Invalid checkpoint boundary')


def stream(source, doc, c):
    """Reconstruct each continuous image. Apply a single proper backbone fit to the entire solute."""
    name = c.name
    step = c.clock['intervals_steps']['nstxout-compressed']
    prev = 2
    transitions = []
    backbone = c.groups['Backbone']
    for ix, x, box, m in p.decoded(source, doc, name):
        try:
            require(ix['step'] == c.clock['initial_step'] + ix['row']*step
                    and abs(ix['relative_ps'] - ix['row']*step*c.clock['dt_ps']) < 1e-6
                    and abs(ix['time_ps'] - c.clock['initial_time_ps'] - ix['relative_ps']) < 1e-6,
                    'Unexpected clock')
            if prev != ix['part']:
                transitions.append({k: ix[k] for k in ('step', 'part', 'relative_ps')})
                prev = ix['part']
            require(x.shape == (mo.N, 3) and np.isfinite(x).all(), 'Invalid coordinates')
            p.b.lattice(box)
            _, _, vol = c.tracker.validate(x)
            fit = p.b.fit(x, c.target, backbone, c.weight)
            if 'protein' in c.stored:
                require(np.allclose(fit, m[c.stored.index('protein')], rtol=0, atol=1e-8),
                        'Stored backbone transform differs')
            require(np.linalg.det(fit[:3]) > .99999999, 'Backbone reflection')
            y = p.b.transform(x, fit)
            require(np.isfinite(y).all(), 'Invalid fitted view')
            yield dict(ix, whole_sha256=p.audit.tr.digest(x, box), C13=name[0],
                       C9_sign=int(np.sign(vol)), H28_reference=c.lig[27]['reference_row'],
                       H29_reference=c.lig[28]['reference_row']), y
        except Exception as exc:
            raise ValueError('%s frame %d step %d %s' % (name, ix['row'], ix['step'], exc)) from exc
    require(transitions == c.status['transitions'], 'Restart transitions differ')


def frame_index(source, doc, c):
    result, digest = [], hashlib.sha256()
    for row, _ in stream(source, doc, c):
        result.append(row)
        digest.update(bytes.fromhex(row['whole_sha256']))
        if len(result) % 5000 == 0:
            print(c.name, len(result), 'frames checked', flush=True)
    require(len(result) == c.status['count'], 'Truncated or extended trajectory')
    return result, digest.hexdigest()

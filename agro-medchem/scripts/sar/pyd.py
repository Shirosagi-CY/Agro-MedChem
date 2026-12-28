"""Read-only bridge from the paired 3ABV production archive to SAR evidence rows."""
import csv
import hashlib
import io
import json
import math
from pathlib import Path

from rdkit import Chem

NAMES = ('R-Pyd', 'S-Pyd')
ORDER = list(range(1, 43))


def _check(ok, where):
    if not ok:
        raise ValueError('3ABV 归档核验失败，请检查 ' + str(where))


def _get(path, digest=None):
    raw = path.read_bytes()
    if digest is not None:
        _check(hashlib.sha256(raw).hexdigest() == digest, path)
    return raw.decode('utf-8-sig')


def _json(path, digest=None):
    return json.loads(_get(path, digest))


def _rows(path, digest):
    return csv.DictReader(io.StringIO(_get(path, digest)), strict=True)


def _row(name, smiles, method, metric, value, unit, protocol, source, warning=''):
    _check(math.isfinite(float(value)), source)
    return dict(compound=name, smiles=smiles, method=method, metric=metric, value=float(value),
                unit=unit, protocol=protocol, source=source, status='REVIEW' if warning else 'PASS',
                warning=warning)


def _pose(folder, audit, job, linkage, name):
    rel = 'md/' + name + '/'
    path = folder / rel
    files = audit['files']
    d = _json(path/'pose.json', files[rel+'pose.json'])
    m, = [x for x in job['members'] if x['name'] == name]
    link = linkage['members'][name]
    cip = {'13': name[0]}
    _check(d['molecule'] == name and d['cip'] == m['cip'] == link['cip'] == cip and
           d['pose_id'] == link['pose_id'] and d['engine'] == 'vina' and
           d['sdf_sha256'] == files[rel+'pose.sdf'] == m['sha256'] == link['sha256'] and
           d['atoms_sha256'] == files[rel+'atoms.csv'], path)
    sdf = _get(path/'pose.sdf', d['sdf_sha256'])
    mol = Chem.MolFromMolBlock(sdf, removeHs=False)
    _check(mol is not None and mol.GetNumAtoms() == 42 and mol.GetConformer().Is3D(), path)
    Chem.AssignStereochemistryFrom3D(mol, replaceExistingTags=True)
    smiles = Chem.MolToSmiles(Chem.RemoveHs(mol), isomericSmiles=True)
    _check(smiles == m['smiles'] and Chem.FindMolChiralCenters(mol) == [(12, name[0])], path)
    atoms = list(_rows(path/'atoms.csv', d['atoms_sha256']))
    mapping = [int(r['reference_row']) for r in atoms]
    h = [28, 29] if name == NAMES[0] else [29, 28]
    _check(mapping == m['mapping']['row_map'] and sorted(mapping) == ORDER and
           mapping[27:29] == h == [link['CH2']['H28'], link['CH2']['H29']], path)
    for i, (r, a) in enumerate(zip(atoms, mol.GetAtoms()), 1):
        _check(int(r['member_row']) == i and r['molecule'] == name and r['reference'] == NAMES[0]
               and r['element'] == a.GetSymbol() and all(abs(float(r[ax+'_A'])-v) < .0001
               for ax, v in zip('xyz', mol.GetConformer().GetAtomPosition(i-1))), path)
        if i in (28, 29):
            _check(r['element'] == 'H' and int(r['parent_row']) == 9 and
                   mol.GetBondBetweenAtoms(8, i-1) is not None, path)
    _check(atoms[15]['element'] == 'O', path)
    return d, atoms, smiles


def _vina(name, smiles, pose, atoms, selection, ranking):
    item, = [r for r in selection['selected'] if r['ligand'] == name]
    row, = [r for r in ranking if r['ligand'] == name and r['selected'] == 'True']
    _check(row['pose_id'] == item['pose_id'] == pose['pose_id'] and row['status'] == item['status'] == 'PASS'
           and item['cip'] == pose['cip'] and item['engine'] == row['engine'] == 'vina'
           and item['selected'] and item['score_kcal_mol'] == pose['score'] == float(row['score_kcal_mol'])
           and item['hbonds'] == int(row['hbonds']) and all(int(row['H%d_reference' % n]) ==
           item['H%d_reference' % n] == int(atoms[n-1]['reference_row']) for n in (28, 29)),
           'Vina / ' + name)
    c = selection['criteria']
    protocol = ('3ABV 模式 B，优先 B173/D91 氢键再按评分选姿势，D···A ≤ %g Å，H···A ≤ %g Å，D–H···A ≥ %g°'
                % (c['donor_acceptor_A'], c['hydrogen_acceptor_A'], c['min_DHA_deg']))
    src = 'live-dock/ranking.csv · %s · seed %s · SHA256 %s' % (
        row['pose_id'], row['seed'], selection['ranking_sha256'])
    return [_row(name, smiles, 'Vina', k, row[field], unit, protocol, src)
            for k, field, unit in [('score', 'score_kcal_mol', 'kcal/mol'), ('nHbond', 'hbonds', '个')]]


def _md(folder, name, smiles, atoms):
    d = _json(folder/'result.json', _get(folder/'result.sha256').strip())
    sel = d['selections']['ligand_pose']
    c = d['settings']
    _check(d['schema'] == '3abv-metrics-v1' and d['member'] == name and d['preview'] is False
           and d['C13'] == name[0] and d['R_reference_H28_H29'] == [int(a['reference_row']) for a in atoms[27:29]]
           and d['identity_checks'] == d['count'] == 10001 and d['first_ps'] == 0
           and d['last_ps'] == 100000 and c['interval_ps'] == 10 and len(d['pocket']) == 18
           and sel['reference'] == d['reference'] == 'production_start' and sel['fit_group'] == 'Pocket_Backbone'
           and sel['measure_group'] == 'LIG_Heavy' and sel['measure_count'] == 26
           and sel['fit_weight'] == sel['rmsd_weight'] == 'equal', folder)
    files = d['files']
    lig = list(_rows(folder/'ligand.csv', files['ligand.csv']))
    _check(len(lig) == 42 and all(all(r[k] == a[k] for k in ('member_row', 'element', 'reference_row'))
           for r, a in zip(lig, atoms)), folder/'ligand.csv')
    columns = {'ligand_pose_A': ('pose_RMSD', 'Å'), 'nHbond': ('nHbond', '个'),
               'B173_O16': ('B173_O16', '%'), 'D91_O16': ('D91_O16', '%')}
    totals = {k: [] for k in columns}
    for i, r in enumerate(_rows(folder/'timeseries.csv', files['timeseries.csv'])):
        _check(int(r['row']) == i+1 and float(r['relative_ps']) == i*10, folder/'timeseries.csv')
        for k in columns:
            x = float(r[k])
            _check(x >= 0 and (k == 'ligand_pose_A' or (x.is_integer() and
                   (k == 'nHbond' or x <= 1))), folder/'timeseries.csv')
            totals[k].append(x)
    summary = list(_rows(folder/'summary.csv', files['summary.csv']))
    protocol = ('3ABV 模式 B，0–100 ns 每 10 ps，口袋骨架拟合配体重原子，相对生产首帧，'
                'D···A ≤ %g Å，D–H···A ≥ %g°，按帧均值或占有率' % (c['DA_A'], c['DHA_deg']))
    result = []
    for k, (metric, unit) in columns.items():
        line, = [r for r in summary if r['metric'] == k and r['source'] == 'motion']
        mean = float(line['mean'])
        _check(len(totals[k]) == int(line['count']) == 10001 and d['summary'][k]['mean'] == mean
               and math.isclose(math.fsum(totals[k])/10001, mean, abs_tol=1e-10), folder/'summary.csv')
        src = 'live-analysis/%s/metrics/summary.csv · %s · SHA256 %s' % (name, k, files['summary.csv'])
        result.append(_row(name, smiles, 'MD', metric, mean * (100 if unit == '%' else 1), unit, protocol, src))
    return result, (d['pocket'], sel, c)


def _dft(base, job_hash, structures):
    fields, esp = base/'fields', base/'esp'
    a, b = _json(base/'fields.done.json'), _json(base/'esp.done.json')
    _check(a['recipe']['job'] == b['recipe']['job'] == _json(base/'job.json')
           and a['recipe']['job']['job_sha256'] == job_hash, base)
    af, bf = a['files'], b['files']
    meta = _json(fields/'analysis.json', af['analysis.json'])
    surface = _json(esp/'analysis/analysis.json', bf['analysis/analysis.json'])
    gas, grid = meta['phases']['gas'], surface['esp']['gas']
    _check(meta['molecule'] == surface['reference'] == NAMES[0]
           and meta['job_sha256'] == surface['job_sha256'] == job_hash and not surface['esp_errors']
           and gas['wave_sha256'] == grid['source_sha256'] == bf['imported/gas.fchk']
           and gas['reference_to_native'] == grid['reference_to_file'] == ORDER
           and grid['unit'] == 'kcal/mol' and grid['density_iso_au'] == .001, base)
    _check(hashlib.sha256((esp/'imported/gas.fchk').read_bytes()).hexdigest() == gas['wave_sha256'], esp)
    table = list(_rows(fields/'atom-map.csv', af['atom-map.csv']))
    for name, (_, atoms, _) in structures.items():
        block = [r for r in table if r['molecule'] == name]
        _check(len(block) == 42 and all(r['gas_wave_row'] == r['reference_row']
               and all(r[k] == atom[k] for k in ('member_row', 'reference_row', 'element'))
               for r, atom in zip(block, atoms)), fields/'atom-map.csv')
    name = NAMES[0]
    smiles = structures[name][2]
    summary, = [r for r in _rows(fields/'summary.csv', af['summary.csv']) if r['phase'] == 'gas']
    sp = gas['spectrum']
    _check(summary['molecule'] == name and gas['basis'] == summary['basis'] and gas['method'] == summary['method']
           and sp == _json(fields/'gas/frontier/gap.json', af['gas/frontier/gap.json'])
           and math.isclose(sp['LUMO_eV'] - sp['HOMO_eV'], sp['gap_eV'], abs_tol=1e-7), fields)
    protocol = '气相 %s/%s，R-Pyd 单独计算' % (gas['method'], gas['basis'])
    source = 'live-dft/fields/summary.csv · gas · SHA256 ' + af['summary.csv']
    warning = '，'.join(dict.fromkeys(gas['warnings'] + [summary['warnings']])).strip('，')
    if 'LUMO / LUMO+1' in sp['close_neighbors']:
        warning += '。LUMO 与 LUMO+1 相隔 %.4f eV，单个轨道解释需复核。' % sp['adjacent_eV']['LUMO / LUMO+1']
    result = []
    for k in ('HOMO', 'LUMO', 'gap'):
        value = float(summary[k + '_eV'])
        _check(math.isclose(value, sp[k + '_eV'], abs_tol=1e-8), fields)
        result.append(_row(name, smiles, 'DFT', k, value, 'eV', protocol, source, warning))
    protocol += '，电子密度 0.001 a.u. 等值面'
    for k in ('min', 'max'):
        point = grid[k]
        _check(point['is_global'] and point['kind'] == k and point['unit'] == 'kcal/mol'
               and point['value'] == point['kcal_mol'], esp)
        src = 'live-dft/esp/analysis/analysis.json · gas/%s · SHA256 %s' % (k, bf['analysis/analysis.json'])
        result.append(_row(name, smiles, 'DFT', 'ESP_'+k, point['value'], 'kcal/mol', protocol, src))
    return result


def read_live(root: Path):
    """Return measured calculation summaries only. No solver, no inferred S orbital or ESP data."""
    root = Path(root)
    folder = root/'live-pose'
    audit = _json(folder/'audit.json', _get(folder/'audit.sha256').strip())
    job_hash = audit['files']['qm/job.json']
    job = _json(folder/'qm/job.json', job_hash)
    linkage = _json(root/'live-mapping.json')
    sel = _json(root/'live-dock/selection.json')
    _check(job['reference'] == audit['reference'] == NAMES[0] and linkage['job_sha256'] == job_hash and
           sel['mode'] == 'B' and sel['receptor'] == '3ABV' and sel['chains'] == ['B', 'C', 'D']
           and sel['dataset_sha256'] == job['dataset_sha256'] and
           sel['handoff_sha256'] == audit['files']['provenance/handoff.json']
           and sel['criteria']['rank_by'] == 'key_hbonds' and sel['criteria']['key_residues'] == ['B:173','D:91'],
           '3ABV / 选姿势与量化交接')
    ranking = list(_rows(root/'live-dock/ranking.csv', sel['ranking_sha256']))
    structures = {name: _pose(folder, audit, job, linkage, name) for name in NAMES}
    _check(structures[NAMES[0]][0]['pose_id'] == job['seed_pose_id'], 'DFT 起始构象')
    rows = _dft(root/'live-dft', job_hash, structures)
    protocols = []
    for name, (pose, atoms, smiles) in structures.items():
        rows.extend(_vina(name, smiles, pose, atoms, sel, ranking))
        md, protocol = _md(root/'live-analysis'/name/'metrics', name, smiles, atoms)
        protocols.append(protocol)
        rows.extend(md)
    _check(protocols[0] == protocols[1], 'R/S 轨迹口袋或分析条件不一致')
    return rows

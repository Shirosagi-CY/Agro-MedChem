"""P2.9.1. Portable, sealed preview of paired 3ABV mode B solute trajectories. No solver."""
import argparse
import json
import re
import shutil
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace
from environment291 import doctor

SCHEMA = 'agro-291-3abv-paired-preview-1'
BLOCKERS = ['SYNTHETIC_TRAJECTORY', 'WAITING_RESP2', 'REVIEW_PARAMETERS',
            'REVIEW_STRUCTURE', 'AMBER_TOPOLOGY_NOT_GENERATED']
INPUT_FILES = ('atoms.csv bonds.csv geometry.csv.gz groups.json handoff.json index.csv.gz '
               'original-atoms.csv original-pose.sdf references.npz result.json solute.csv solute.ndx '
               'solute.npz system-map.csv.gz transforms.npz').split()
OUTPUT_FILES = ('atom-crosswalk.csv residue-crosswalk.csv hydrogens.csv ligand.csv landmarks.csv '
                'analysis.ndx frames.csv result.json').split()


def load_source(folder):
    import mapping291 as m
    from mw import require
    expected = {'manifest.json', 'manifest.sha256', 'summary.csv'}
    expected.update(n+'/'+file for n in m.NAMES for file in INPUT_FILES)
    actual = {f.relative_to(folder).as_posix() for f in folder.rglob('*') if f.is_file()}
    require(actual == expected, 'Expected one complete paired P2.8.1 preview, no extra files')
    doc, contexts, _ = m.pair.prepare(SimpleNamespace(source=folder, contacts=None))
    m.check_clock(doc)
    return doc, contexts


def tables(c, src):
    import mapping291 as m
    a, r = m.crosswalk(src/c.name, c)
    return {'atom-crosswalk.csv': a, 'residue-crosswalk.csv': r, 'ligand.csv': a[m.mo.P:],
            'hydrogens.csv': [v for v in a if v['element'] == 'H'],
            'landmarks.csv': [v for v in a if v['site'] in m.EXPECTED and
                              (v['atom'] == m.EXPECTED[v['site']][1] or
                               v['chain'] == 'L' and v['atom'] in
                               ('C9', 'C13', 'H28', 'H29', 'H35', 'H36', 'H38', 'H39', 'F21', 'F22'))]}


def summary(c, fingerprint):
    return dict(member=c.name, pose_id=c.status['pose_id'], task=c.status['task'],
                frames=c.status['count'], whole_sequence_sha256=fingerprint, joins=len(c.status['transitions']),
                atoms=len(c.rows), protein_atoms=len(c.groups['Protein']), ligand_atoms=len(c.lig),
                hydrogens=len(c.h), ligand_H=len(c.groups['LIG_H']), residues=len(set(
                    (v['chain'], v['resid']) for v in c.rows)), C13=c.name[0],
                H28_reference=int(c.lig[27]['reference_row']), H29_reference=int(c.lig[28]['reference_row']),
                orientation_checks=len(c.tracker.centers), charge_source='ZERO_PLACEHOLDER',
                amber_verified=False, calculation_ready=False)


def contract(src, doc, members):
    import prep281 as p
    from mw import sha
    return dict(schema=SCHEMA, **p.FLAGS, source_sha256=sha(src/'manifest.json'),
                upstream274_sha256=doc['source'], receptor='3ABV', model='B', chains=['B', 'C', 'D'],
                scope='SYNTHETIC_SOLUTE_ONLY', clock=doc['clock'], route=doc['route'],
                charge_source='ZERO_PLACEHOLDER', amber_indices='PLANNED_ONLY', blockers=BLOCKERS,
                fit='Backbone', reference=doc['reference'], mass_weighted=doc['mass_weighted'],
                fitted_unit='angstrom', fitted_box=None, members=members,
                calculation_ready=False, mmpbsa_executed=False, topology_converted=False)


def check_table(path, expected):
    from poses import csvrows
    from mw import require
    got = csvrows(path)
    require(len(got) == len(expected) and all({k: str(x) for k, x in row.items()} == actual
            for row, actual in zip(expected, got)), 'Table differs: '+str(path))


def open_package(root, expected_sha=None):
    import mapping291 as m
    from mw import require, read, sha
    meta = m.p.seal(root)
    if expected_sha is not None:
        require(re.fullmatch('[0-9a-fA-F]{64}', expected_sha) and
                sha(root/'manifest.json') == expected_sha.lower(), 'Transfer digest mismatch')
    src = root/'source'
    doc, contexts = load_source(src)
    expected = {'environment.json', 'summary.csv', 'manifest.json', 'manifest.sha256'}
    expected.update(n+'/'+file for n in m.NAMES for file in OUTPUT_FILES)
    expected.update(f.relative_to(root).as_posix() for f in src.rglob('*') if f.is_file())
    require({f.relative_to(root).as_posix() for f in root.rglob('*') if f.is_file()} == expected,
            'Unrecognized package file')
    env = read(root/'environment.json')
    require(env['schema'] == 'agro-291-environment-1' and env['permit_execution'] is False
            and env['local']['runtime_verified'] is False, 'Invalid inventory')
    members = {}
    for n, c in contexts.items():
        d = root/n
        for file, rows in tables(c, src).items():
            check_table(d/file, rows)
        require((d/'analysis.ndx').read_text('utf8') == m.p.g.ndx(m.GROUPS), 'Invalid index partition')
        q = read(d/'result.json')
        require(q == summary(c, q['whole_sequence_sha256']), 'Invalid member summary')
        members[n] = q
    check_table(root/'summary.csv', list(members.values()))
    require(meta == dict(contract(src, doc, members), files=meta['files']), 'Preview contract changed')
    return meta, doc, contexts


def verify(root, expected_sha=None):
    import mapping291 as m
    from mw import require, sha
    before = sha(root/'manifest.json')
    meta, doc, contexts = open_package(root, expected_sha)
    for n, c in contexts.items():
        rows, digest = m.frame_index(root/'source', doc, c)
        check_table(root/n/'frames.csv', rows)
        require(meta['members'][n] == summary(c, digest), 'Trajectory digest mismatch')
    require(m.p.seal(root) == meta and sha(root/'manifest.json') == before, 'Changed while reading')
    return meta


def frames(root, member):
    """Yield checked synthetic (frame metadata, fitted [7590,3] in A). No periodic box after rotation."""
    import mapping291 as m
    from mw import require
    from poses import csvrows
    meta, doc, contexts = open_package(root)
    require(member in contexts, 'Unknown preview member')
    index = csvrows(root/member/'frames.csv')
    require(len(index) == meta['members'][member]['frames'], 'Wrong frame count')
    for row, coords in m.stream(root/'source', doc, contexts[member]):
        require(index[row['row']-1] == {k: str(x) for k, x in row.items()}, 'Wrong frame record')
        yield row, coords


def preview(args):
    import mapping291 as m
    from mw import save, table, sha, require
    source, out = args.source, args.out
    m.p.fresh(out, source)
    env = doctor(args.distro, args.linux_python)
    digest = sha(source/'manifest.json')
    doc, contexts = load_source(source)
    with tempfile.TemporaryDirectory(dir=str(out.parent), prefix='preview291_') as work:
        root = Path(work)/'out'
        root.mkdir()
        src = root/'source'
        shutil.copytree(source, src)
        require(m.p.seal(src) == doc and sha(src/'manifest.json') == digest, 'Copy differs from source')
        save(root/'environment.json', env)
        members = {}
        for n, c in contexts.items():
            d = root/n
            d.mkdir()
            for file, rows in tables(c, src).items():
                table(d/file, rows)
            save(d/'analysis.ndx', m.p.g.ndx(m.GROUPS))
            rows, fingerprint = m.frame_index(src, doc, c)
            table(d/'frames.csv', rows)
            members[n] = summary(c, fingerprint)
            save(d/'result.json', members[n])
        table(root/'summary.csv', list(members.values()))
        require(m.p.seal(source) == doc and sha(source/'manifest.json') == digest, 'Input changed during import')
        meta = m.p.w.r.minimize.publish(root, contract(src, doc, members))
        require(open_package(root)[0] == meta, 'Failed final handoff check')
        m.p.commit(root, out)
    return meta


def main():
    cli = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    sub = cli.add_subparsers(dest='cmd', required=True)
    for name in ('doctor', 'preview'):
        parser = sub.add_parser(name, allow_abbrev=False)
        parser.add_argument('--distro', help='Windows only, explicitly probe an installed WSL distro')
        parser.add_argument('--linux-python', help='Absolute Python path inside the selected distro')
        if name == 'preview':
            parser.add_argument('--source', type=Path, required=True, help='Paired P2.8.1 preview directory')
            parser.add_argument('--out', type=Path, required=True, help='Fresh directory outside the source')
    check = sub.add_parser('verify', allow_abbrev=False)
    check.add_argument('--check', type=Path, required=True)
    check.add_argument('--sha256', help='Expected manifest digest retained before transfer')
    a = cli.parse_args()
    if a.cmd == 'doctor':
        print(json.dumps(doctor(a.distro, a.linux_python), ensure_ascii=False, indent=2))
        return
    meta = verify(a.check, a.sha256) if a.cmd == 'verify' else preview(a)
    print('P2.9.1 SYNTHETIC ONLY |', {n: v['frames'] for n, v in meta['members'].items()},
          '| NO CALCULATION |', ', '.join(meta['blockers']))


if __name__ == '__main__':
    try:
        main()
    except Exception as exc:
        sys.exit('P2.9.1 REVIEW: '+str(exc))

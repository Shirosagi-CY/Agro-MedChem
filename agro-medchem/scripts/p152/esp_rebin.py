"""Re-export an aligned 5 kcal/mol area table from a verified ESP wavefunction."""
import argparse
import math
import json
import re
from pathlib import Path

from mw import Engine, require, sha, table
from surface import histogram


def rebin(args):
    prior = json.loads((args.result / 'esp.json').read_text(encoding='utf-8-sig'))
    require(sha(args.wave) == prior['source_sha256'], 'Different wavefunction than the reference ESP result')
    step = float(prior['spacing_bohr'])
    require(.05 <= step <= .35 and prior['density_iso_au'] == .001, 'Unsupported surface definition')
    # Preserve a grid boundary at zero. Every second boundary is a multiple of ten.
    limit = max(10, 10 * math.ceil(max(abs(float(prior[k]['kcal_mol'])) for k in ('min', 'max')) / 10))
    bins = 2 * limit // 5
    require(4 <= bins <= 300, 'Too many area intervals')
    menu = f'12\n3\n{step:.6f}\n0\n9\nall\n{-limit},{limit}\n{bins}\n3\n-1\n-1\nq\n'
    log = Engine(args.threads, args.multiwfn, args.settings).run(args.wave, args.out, menu, [])
    rows, area = histogram(log, bins, 'kcal/mol', [-limit, limit])
    require(re.search(r'Electron density, iso:\s+0\.00100\b', log)
            and re.search(r'Spacing of grid points for generating molecular surface:\s+' + re.escape(f'{step:.6f}'), log)
            and abs(area - prior['area_A2']) < .001, 'Inconsistent surface or integrated area')
    table(args.out / 'histogram.csv', rows)
    print('verified', bins, 'intervals of 5 kcal/mol, area', area, 'A^2')


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ('result', 'wave', 'out'):
        cli.add_argument(name, type=Path)
    cli.add_argument('--threads', type=int, default=4)
    cli.add_argument('--multiwfn')
    cli.add_argument('--settings', type=Path)
    rebin(cli.parse_args())

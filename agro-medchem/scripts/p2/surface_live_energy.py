"""Read-only GB surface audit for 3ABV. Compare both outputs without redistributing differences."""
from hashlib import sha256
from pathlib import Path
import re

import numpy as np
from parse_live_energy import COLUMNS, PARTS, expect, lines, read_terms, require

TENSION = .0072
COMPONENTS = {'complex':(7590,480), 'receptor':(7548,479), 'ligand':(42,1)}
LABELS = ('TDC','SDC','BDC')


def _surface(raw, n):
    rows = [s.split() for s in raw.decode('ascii').splitlines() if s.strip()]
    require(len(rows)==n+1 and rows[0]==['#Frame','SA_00001'] and
            all(len(r)==2 and r[0]==str(i) for i,r in enumerate(rows[1:],1)),
            'Missing, extra or off-clock GB surface records')
    area = np.array([float(r[1]) for r in rows[1:]])
    require(np.isfinite(area).all() and (area>0).all(), 'Invalid GB surface area')
    return area*TENSION


def _mdout(text, count, kind):
    """Sander prints a single ESURF energy followed by several different ESURF area fields."""
    natom,nres = COMPONENTS[kind]
    header,*blocks = re.split(r'(?m)^[ \t]*FINAL RESULTS[ \t]*$',text)
    require(len(blocks)==count, 'Wrong number of GB mdout frames')
    for key,value in (('NATOM',natom),('NRES',nres),('igb',5),('gbsa',2),
                      ('idecomp',2),('surften',TENSION)):
        records = re.findall(r'\b'+key+r'\s*=\s*([^\s,]+)',header)
        require(records and all(float(x)==value for x in records),'Unexpected GB mdout '+key)
    for block in blocks:
        energy, = re.findall(r'(?m)^[ \t]*ESURF\s*=\s*(\S+)[ \t]*$',block)
        total, = re.findall(r'CHECK DECOMP - TOTAL ENERGIES[^\n]*\n[^=]*INTERNAL=[^\n]*\n'
                            r'[^\n]*\n[ \t]*EGB\s*=\s*\S+\s+ESURF\s*=\s*(\S+)',block)
        energy,total = float(energy),float(total)
        require(total>0 and abs(energy-total*TENSION)<=.000051,'GB mdout ESURF or CHECK DECOMP area changed')
        # Last column is SAS in square angstrom, rounded to 0.001 per residue.
        parts = np.empty((3,nres))
        counts = dict.fromkeys(LABELS,0)
        for line in block.splitlines():
            part = line[:3]
            if part in counts:
                counts[part] += 1
                i = counts[part]
                require(i<=nres and len(line)>=60 and int(line[3:10])==i,
                        'Missing or misordered Sander decomposition')
                parts[LABELS.index(part),i-1] = float(line.rstrip()[-9:])
        require(set(counts.values())=={nres} and np.isfinite(parts).all()
                and abs(parts[0].sum()-total)<=.0005*nres+.000051
                and np.max(abs(parts[0]-parts[1]-parts[2]))<=.001501,
                'Broken Sander surface decomposition')
        yield energy,parts*TENSION


def _residues(path, expected):
    """Verify the nonpolar column at every COM residue, including the isolated ligand at COM 480."""
    stream = lines(path)
    expect(stream,('Generalized Born Decomposition Energies',))
    max_error = 0.
    labels = {}
    for name,values in zip(('Complex:', 'Receptor:', 'Ligand:', 'DELTAS:'),expected):
        expect(stream,(name,))
        size = values.shape[-1]
        offset = 479 if size==1 else 0
        for part,heading in enumerate(PARTS):
            expect(stream,(heading,))
            expect(stream,COLUMNS)
            for frame in range(len(values)):
                seen = set()
                for _ in range(size):
                    row = next(stream,())
                    require(len(row)==len(COLUMNS) and row[0]==str(frame+1),
                            'Missing or off-clock GB residue surface record')
                    rid = int(row[1].rsplit(':',1)[-1])
                    require(offset<rid<=offset+size and rid not in seen
                            and row[1].startswith('L:' if rid==480 else 'R:')
                            and labels.setdefault(rid,row[1])==row[1],'Wrong GB residue index')
                    seen.add(rid)
                    error = abs(float(row[6])-float(values[frame,part,rid-offset-1]))
                    require(error<=.00500001, f'GB residue surface mismatch {name} {frame+1} {rid} {LABELS[part]}')
                    max_error = max(max_error,error)
    require(next(stream,None) is None,'Extra GB residue records')
    return max_error


def audit(folder, model, count, ranks):
    """Reconcile cpptraj areas with raw-terms and Sander decomposition with raw-residues.

    The caller still validates the original segment token, atom map, solver outputs
    and convergence. Return new hashes even when legacy accepted.json omitted them.
    """
    if model=='PB':
        return {}
    require(model=='GB' and type(count) is int and type(ranks) is int and 1<=ranks<=count,
            'Invalid GB surface audit request')
    folder = Path(folder)
    n,extra = divmod(count,ranks)
    sizes = [n+int(i<extra) for i in range(ranks)]
    for suffix in ('_surf.dat.','.mdout.'):
        stem = '_GMXMMPBSA_'
        expected = {stem+k+'_gb'+suffix+str(i) for k in COMPONENTS for i in range(ranks)}
        actual = {p.name for p in folder.glob(stem+'*_gb'+suffix+'*')}
        require(actual==expected and all((folder/k).is_file() and not (folder/k).is_symlink() for k in actual),
                'Missing, extra or linked GB rank file '+suffix)
    hashes,global_terms,local_terms,parts = {},[],[],[]
    for kind in COMPONENTS:
        values,details = [],[]
        for i,size in enumerate(sizes):
            prefix = '_GMXMMPBSA_'+kind+'_gb'
            surface = folder/(prefix+'_surf.dat.'+str(i))
            raw = surface.read_bytes()
            hashes[surface.name] = sha256(raw).hexdigest()
            values.extend(_surface(raw,size))
            mdout = folder/(prefix+'.mdout.'+str(i))
            details.extend(_mdout(mdout.read_text('utf-8',errors='replace'),size,kind))
        global_terms.append(np.array(values))
        local_terms.append(np.array([v[0] for v in details]))
        parts.append(np.array([v[1] for v in details]))
    delta = global_terms[0]-global_terms[1]-global_terms[2]
    local = local_terms[0]-local_terms[1]-local_terms[2]
    parts.append(parts[0]-np.concatenate(parts[1:],axis=2))
    values = read_terms(folder,'GB',count,(folder/'summary.dat').read_text('utf-8-sig'))
    error = float(np.max(abs(values[:,:,8]-np.array([*global_terms,delta]))))
    require(error<=.00500001,'GB raw ESURF does not match cpptraj surface')
    residue_error = _residues(folder/'raw-residues.csv',parts)
    return dict(model='GB',count=count,ranks=ranks,frames_per_rank=sizes,surface_sha256=hashes,
                tension_kcal_mol_A2=TENSION,max_abs_total_csv_error=error,
                max_abs_residue_csv_error=residue_error,mean_total_minus_decomp=float(np.mean(delta-local)),
                max_abs_total_minus_decomp=float(np.max(abs(delta-local))),
                total_delta_kcal_mol=delta.tolist(),decomp_delta_kcal_mol=local.tolist())

"""Structure-only enantiomer detection and all-atom correspondence.
Permutations in memory are source-index -> destination-index, zero based.
"""
from itertools import permutations
from collections import Counter
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDetermineBonds, rdCIPLabeler

from chemistry import Review, signature, check_geometry


def coordinates(m):
    return m.GetConformer().GetPositions()


def stereo(m):
    m = Chem.Mol(m)
    if not m.GetNumConformers() or not m.GetConformer().Is3D():
        raise Review("Expected validated 3D all-atom structure")
    for a in m.GetAtoms():
        a.SetAtomMapNum(0)
    Chem.RemoveStereochemistry(m)
    Chem.AssignStereochemistryFrom3D(m, replaceExistingTags=True)
    rdCIPLabeler.AssignCIPLabels(m)
    for site in Chem.FindPotentialStereo(m):
        if str(site.type) not in ("Atom_Tetrahedral", "Bond_Double") or str(site.specified) != "Specified":
            raise Review("Unresolved/unsupported stereo element")
    return m


def placed(m, xyz):
    p = Chem.Mol(m)
    if np.shape(xyz) != (p.GetNumAtoms(), 3) or not np.isfinite(xyz).all():
        raise Review("Coordinate shape or finiteness error")
    conf = p.GetConformer()
    for i, point in enumerate(xyz):
        conf.SetAtomPosition(i, tuple(map(float, point)))
    return p


def reflect(m):
    return stereo(placed(m, coordinates(m) * [-1, 1, 1]))


def labels(m):
    return {str(a.GetIdx()+1): a.GetProp('_CIPCode') for a in m.GetAtoms() if a.HasProp('_CIPCode')}


def pair_key(m):
    return tuple(sorted((signature(m), signature(reflect(m)))))


def priority(m):
    c = Counter(labels(m).values())
    return (-c['R'], c['S'], signature(m))


def neighbors(m, i, hydrogen=False):
    return [n.GetIdx() for n in m.GetAtomWithIdx(i).GetNeighbors()
            if (n.GetAtomicNum() == 1) == hydrogen]


def proper_rotation(x, y):
    a, _, b = np.linalg.svd(x.T @ y)
    return a @ np.diag([1., 1., np.linalg.det(a @ b)]) @ b


def unit(x):
    return x / np.linalg.norm(x, axis=1, keepdims=True)


def signed(points):
    return float(np.linalg.det(points[:3] - points[3]))


def graph(m, distances_only):
    # Hydrogens are dealt with locally so methyl permutations never cause
    # factorial explosion across the molecule.
    ids = [a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() != 1]
    if not ids:
        raise Review("No heavy atom scaffold")
    rw = Chem.RWMol()
    for i in ids:
        a = m.GetAtomWithIdx(i)
        atom = Chem.Atom(a.GetAtomicNum())
        atom.SetNoImplicit(True)
        atom.SetIsotope(a.GetIsotope())
        rw.AddAtom(atom)
    indices = {i: j for j,i in enumerate(ids)}
    for b in m.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in indices and j in indices:
            rw.AddBond(indices[i], indices[j], Chem.BondType.SINGLE if distances_only else b.GetBondType())
    mol = rw.GetMol()
    mol.UpdatePropertyCache(strict=False)
    return ids, mol


def from_coordinates(z, xyz):
    if len(z) != len(xyz) or not np.isfinite(xyz).all():
        raise Review("Invalid external geometry")
    pt = Chem.GetPeriodicTable()
    rows = [f"{pt.GetElementSymbol(int(k))} {x:.10f} {y:.10f} {v:.10f}"
            for k,(x,y,v) in zip(z, xyz)]
    m = Chem.MolFromXYZBlock(str(len(z))+"\nrecovered\n"+"\n".join(rows)+"\n")
    if not m:
        raise Review("External coordinates unreadable")
    rdDetermineBonds.DetermineConnectivity(m)
    return m


def match(source, target, mirror=False, external=False):
    """A rigid fit ranks graph maps. Signed tetrahedra resolve prochiral sites.
    Return the actual permutation, not a sorted set of atoms.
    """
    xmol = reflect(source) if mirror else stereo(source)
    if not external and signature(xmol) != signature(stereo(target)):
        raise Review("Input stereochemical graphs do not match requested relation")
    if source.GetNumAtoms()!=target.GetNumAtoms() or source.GetNumBonds()!=target.GetNumBonds():
        raise Review("Atom/bond count changed")
    xs, g = graph(xmol, external)
    ys, h = graph(target, external)
    if len(xs)!=len(ys) or g.GetNumBonds()!=h.GetNumBonds():
        raise Review("Heavy-atom topology changed")
    candidates = h.GetSubstructMatches(g, uniquify=False, maxMatches=4097)
    if len(candidates) > 4096:
        raise Review("Too many heavy-atom permutations, provide an annotated template")
    x, y = coordinates(xmol), coordinates(target)
    solutions = []
    for candidate in candidates:
        pair = dict(zip(xs, [ys[k] for k in candidate]))
        if not external and any(xmol.GetAtomWithIdx(i).GetFormalCharge()!=target.GetAtomWithIdx(j).GetFormalCharge()
                                for i,j in pair.items()):
            continue
        left = x[xs] - x[xs].mean(axis=0)
        right = y[list(pair.values())]
        right = right - right.mean(axis=0)
        rot = proper_rotation(left, right)
        residual = float(np.sqrt(np.mean(np.sum((left @ rot-right)**2,axis=1))))
        amb = []
        valid = True
        for i in xs:
            j = pair[i]
            hx, hy = neighbors(xmol,i,True), neighbors(target,j,True)
            if len(hx)!=len(hy):
                valid=False
                break
            anchors = neighbors(xmol,i)
            if len(hx)+len(anchors)!=4 and not hx:
                continue
            local = rot
            if len(anchors)>=2:
                local = proper_rotation(unit(x[anchors]-x[i]),unit(y[[pair[a] for a in anchors]]-y[j]))
            options = []
            for perm in permutations(hy):
                if any(xmol.GetAtomWithIdx(a).GetIsotope()!=target.GetAtomWithIdx(b).GetIsotope()
                       for a,b in zip(hx,perm)):
                    continue
                if len(anchors)+len(hx)==4:
                    d1 = signed(x[anchors+hx])
                    d2 = signed(y[[pair[a] for a in anchors]+list(perm)])
                    if abs(d1) < .01 or abs(d2)<.01 or d1*d2 <= 0:
                        continue
                err = float(np.sum(((x[hx]-x[i]) @ local - (y[list(perm)]-y[j]))**2)) if hx else 0.
                options.append((err, perm))
            if not options:
                valid=False
                break
            options.sort()
            pair.update(zip(hx,options[0][1]))
            if len(options)>1 and (len(hx)>2 or len(anchors)<2 or options[1][0]-options[0][0]<1e-4):
                amb.append(hx)
        if not valid or len(pair)!=len(x) or len(set(pair.values()))!=len(y):
            continue
        order = [pair[k] for k in range(len(x))]
        ordered = y[order]
        # Require the mapped 3D configuration (including E/Z) to agree.
        try:
            rebuilt = stereo(placed(xmol, ordered))
            if signature(rebuilt)!=signature(xmol) or labels(rebuilt)!=labels(xmol):
                continue
        except (ValueError, RuntimeError):
            continue
        err = float(np.sqrt(np.mean(np.sum(((x-x.mean(axis=0))@rot -
                                          (ordered-ordered.mean(axis=0)))**2,axis=1))))
        solutions.append((residual,err,order,amb))
    if not solutions:
        raise Review("No bijective atom match preserving connectivity, hydrogen parents and stereo")
    solutions.sort()
    heavy, all_rms, order, ambiguous = solutions[0]
    for other, rms, ids, _ in solutions[1:]:
        if other-heavy>.05 and heavy<.75:
            break
        for i, j in enumerate(ids):
            if j!=order[i]:
                ambiguous.append([i,order.index(j)])
    if heavy>1.5:
        raise Review(f"Large conformer difference ({heavy:.3f} A), review atom assignment")
    check_geometry(placed(xmol,y[order]))
    return dict(mirror=mirror, row_map=[k+1 for k in order], heavy_rms_A=round(heavy,7),
                full_rms_A=round(all_rms,7), heavy_candidates=len(candidates),
                validated_candidates=len(solutions),
                equivalent_charge_required=[list(ids) for ids in sorted(
                    {tuple(sorted(k+1 for k in group)) for group in ambiguous})])


def permutation(mapping):
    order = np.asarray(mapping['row_map'], dtype=int)-1
    if sorted(order.tolist())!=list(range(len(order))):
        raise Review("Map is not a permutation")
    return order


def verify_equivalence(mapping, q, tol=1e-6):
    for ids in mapping['equivalent_charge_required']:
        if np.ptp(np.asarray(q)[np.asarray(ids)-1]) > tol:
            raise Review(f"Ambiguous labels at source atoms {ids} with unequal charges")

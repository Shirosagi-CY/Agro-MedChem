"""Read, pre-optimize, validate and export a single ligand without running Gaussian."""
import math
import re
import subprocess

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, Crippen, Descriptors, Lipinski, rdDetermineBonds, rdMolDescriptors


class Review(ValueError):
    """Cannot establish a safe chemical identity for downstream processing."""


def obabel(exe, text, src, dst, report):
    cmd = [exe, "-i" + src, "-o" + dst]
    if dst == "gjf":
        cmd += ["-xb", "-xk", "# geom=connectivity"]
    run = subprocess.run(cmd, input=text.encode(), capture_output=True, timeout=90)
    log = run.stderr.decode("utf8", "replace").strip()
    report.setdefault("openbabel", []).append({"from": src, "to": dst, "log": log})
    if run.returncode or not run.stdout.strip() or "0 molecules converted" in log:
        raise ValueError("Open Babel failed: " + log[-500:])
    return run.stdout.decode("utf-8", "replace").replace("\r\r\n", "\n").replace("\r\n", "\n")


def read_gjf(text, warnings, reference=None):
    if re.search(r"(?im)^\s*--link1--", text):
        raise Review("Multi-step Gaussian file. Supply a single geometry.")
    sections = re.split(r"\n[ \t]*\n(?:[ \t]*\n)*", text.strip())
    if len(sections) < 3 or not re.search(r"(?m)^\s*#", sections[0]):
        raise ValueError("Expected Gaussian route, title, and charge/multiplicity + Cartesian geometry")
    if re.search(r"\b(units\s*=?\s*\(?\s*(bohr|au)|oniom|counterpoise|"
                 r"modredundant|addredundant|[a-z]*gic|readfreeze|freeze|frozen)\b", sections[0], re.I):
        raise Review("Expected a single Cartesian geometry in angstroms")
    rows = sections[2].splitlines()
    header = rows[0].replace(",", " ").split()
    if len(header) != 2:
        raise Review("Multiple Gaussian fragments/charge definitions")
    charge, spin = map(int, header)
    if spin != 1:
        raise Review(f"Multiplicity {spin} requires a separate force-field assessment")
    pt = Chem.GetPeriodicTable()
    atom_lines = []
    for row in rows[1:]:
        fields = row.replace(",", " ").split()
        if len(fields) == 5 and fields[1] == "0":
            del fields[1]
        if len(fields) != 4 or not re.fullmatch(r"[A-Za-z]{1,2}|\d+", fields[0]):
            raise Review("Unsupported Gaussian geometry, labels, constraints or Z-matrix")
        element = fields[0].capitalize()
        if element.isdigit():
            element = pt.GetElementSymbol(int(element))
        xyz = [float(re.sub("[dD]", "E", x)) for x in fields[1:]]
        if not all(map(math.isfinite, xyz)):
            raise Review("Non-finite Gaussian coordinate")
        atom_lines.append(element + " " + " ".join(map(str, xyz)))
    if not atom_lines:
        raise ValueError("Gaussian geometry is empty")
    geom = Chem.MolFromXYZBlock(str(len(atom_lines)) + "\nGJF\n" + "\n".join(atom_lines) + "\n")
    if geom is None:
        raise ValueError("Could not parse Cartesian geometry")
    explicit = re.search(r"\bconnectivity\b", sections[0], re.I)
    if len(sections) > (4 if explicit else 3):
        raise Review("Extra Gaussian sections may contain constraints. Supply geometry only.")
    if explicit:
        if len(sections) < 4:
            raise Review("Gaussian connectivity requested but missing")
        bonds = {1.: Chem.BondType.SINGLE, 2.: Chem.BondType.DOUBLE,
                 3.: Chem.BondType.TRIPLE, 1.5: Chem.BondType.AROMATIC}
        mol = Chem.RWMol(geom)
        seen = set()
        for row in sections[3].splitlines():
            items = row.split()
            if len(items) % 2 == 0:
                raise Review("Malformed Gaussian connectivity")
            idx = int(items[0]) - 1
            if idx in seen or idx not in range(len(atom_lines)):
                raise Review("Invalid Gaussian atom index")
            seen.add(idx)
            for target, order in zip(items[1::2], items[2::2]):
                dst = int(target) - 1
                if (dst not in range(len(atom_lines)) or dst == idx or
                        float(order) not in bonds or mol.GetBondBetweenAtoms(idx, dst)):
                    raise Review("Invalid Gaussian bond index, order or duplicate")
                mol.AddBond(idx, dst, bonds[float(order)])
        mol = mol.GetMol()
        if reference is not None:
            # GJF encodes total charge only. Preserve source atom charges while
            # independently checking the exported element and bond tables.
            if reference.GetNumAtoms() != mol.GetNumAtoms():
                raise Review("Gaussian atom count changed")
            for src, dest in zip(reference.GetAtoms(), mol.GetAtoms()):
                dest.SetFormalCharge(src.GetFormalCharge())
        for atom in mol.GetAtoms():
            atom.SetNoImplicit(True)
        try:
            Chem.SanitizeMol(mol)
            if Chem.GetFormalCharge(mol) != charge or any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
                raise ValueError("Undetermined charges")
        except ValueError:
            if reference is not None:
                raise Review("Exported GJF is inconsistent with the source formal charges")
            # Gaussian connectivity has no atom-by-atom formal charges.
            infer = Chem.Mol(mol)
            rdDetermineBonds.DetermineBondOrders(infer, charge=charge)
            warnings.append("Formal charges/bond orders inferred from Gaussian topology")
            mol = infer
    else:
        if reference is not None:
            raise Review("Missing connectivity in exported Gaussian geometry")
        mol = geom
        rdDetermineBonds.DetermineBonds(mol, charge=charge)
        warnings.append("Gaussian connectivity inferred from geometry. Check bond orders.")
    if Chem.GetFormalCharge(mol) != charge:
        raise Review("Gaussian net charge differs from inferred charge")
    return mol


def read_structure(rec, exe, report):
    fmt, data = rec.kind, rec.data
    warnings = report["warnings"]
    if rec.error:
        raise ValueError(rec.error)
    if fmt == "smi":
        params = Chem.SmilesParserParams()
        params.removeHs = False
        params.parseName = False
        mol = Chem.MolFromSmiles(data, params)
    elif fmt in ("sdf", "mol"):
        mol = Chem.MolFromMolBlock(data, removeHs=False)
    elif fmt == "mol2":
        lines = check_mol2_table(data)
        mol = Chem.MolFromMol2Block(data, removeHs=False)
        if mol is None or (not any(a.GetAtomicNum() == 1 for a in mol.GetAtoms())
                           and any(a.GetNumRadicalElectrons() for a in mol.GetAtoms())):
            converted = obabel(exe, data, "mol2", "sdf", report)
            mol = Chem.MolFromMolBlock(converted, removeHs=False)
            warnings.append("MOL2 read via Open Babel. Check bond orders and hydrogens.")
        if mol is not None:
            if mol.GetNumAtoms() != len(lines):
                raise Review("MOL2 atom count changed on reading")
            expected = np.array([[float(x) for x in row[2:5]] for row in lines])
            if not np.allclose(expected, mol.GetConformer().GetPositions(), rtol=0, atol=0.0002):
                raise Review("MOL2 coordinates reordered on reading")
        if all(len(row) >= 9 and float(row[8]) == 0 for row in lines):
            warnings.append("All input MOL2 partial charges are zero. Not usable as fitted charges.")
    elif fmt == "gjf":
        mol = read_gjf(data, warnings)
    elif fmt == "xyz":
        mol = Chem.MolFromXYZBlock(data)
        if mol is not None:
            rdDetermineBonds.DetermineBonds(mol, charge=0)
        warnings.append("XYZ assumed neutral. Connectivity inferred from coordinates.")
    elif fmt == "pdb":
        if len(re.findall(r"(?m)^MODEL\b", data)) > 1 or re.search(r"(?m)^ATOM  ", data):
            raise Review("P0 accepts only a single HETATM ligand PDB")
        mol = Chem.MolFromPDBBlock(data, removeHs=False)
        warnings.append("PDB ligand. Check bond orders and formal charge against a reference.")
    else:
        raise ValueError("Unrecognized input format")
    if mol is None or not mol.GetNumAtoms():
        raise ValueError("Cannot parse a nonempty molecule or sanitize its valence")
    if len(Chem.GetMolFrags(mol)) != 1:
        raise Review("Multiple fragments. Confirm salt/solvent handling before optimization.")
    if any(a.GetAtomicNum() == 0 or a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        raise Review("Dummy atoms or radical detected")
    if mol.GetNumAtoms() < 2 and Chem.AddHs(mol).GetNumAtoms() == 1:
        raise Review("Isolated atom has no internal geometry to minimize")
    mol.SetProp("_Name", rec.name)
    return mol


def mol2_rows(text):
    body = text.split("@<TRIPOS>ATOM", 1)[1].split("@<TRIPOS>", 1)[0]
    return [s.split() for s in body.splitlines() if s.strip() and not s.lstrip().startswith("#")]


def check_mol2_table(text):
    """Validate identifiers before any reader can normalize or discard them."""
    if text.count("@<TRIPOS>ATOM") != 1 or text.count("@<TRIPOS>BOND") != 1:
        raise Review("Expected one MOL2 atom table and one bond table")
    header = text.split("@<TRIPOS>MOLECULE", 1)[1].splitlines()
    if len(header) < 3 or len(header[2].split()) < 2:
        raise ValueError("Missing MOL2 atom/bond counts")
    expected = tuple(map(int, header[2].split()[:2]))
    atoms = mol2_rows(text)
    table = text.split("@<TRIPOS>BOND", 1)[1].split("@<TRIPOS>", 1)[0]
    bonds = [s.split() for s in table.splitlines() if s.strip() and not s.lstrip().startswith("#")]
    if expected != (len(atoms), len(bonds)) or not atoms:
        raise Review("MOL2 atom/bond count mismatch")
    for index, fields in enumerate(atoms, 1):
        if len(fields) < 6 or int(fields[0]) != index:
            raise Review("Expected unique sequential MOL2 atom IDs starting at 1")
        values = fields[2:5] + fields[8:9]
        if not all(math.isfinite(float(value)) for value in values):
            raise Review("Non-finite MOL2 coordinates or partial charge")
    seen, ids = set(), set()
    for fields in bonds:
        if len(fields) < 4:
            raise Review("Incomplete MOL2 bond")
        bid, i, j = map(int, fields[:3])
        pair = min(i, j), max(i, j)
        if (bid < 1 or bid in ids or i == j or pair in seen
                or pair[0] < 1 or pair[1] > len(atoms)):
            raise Review("MOL2 bond has a duplicate ID or invalid endpoints")
        ids.add(bid)
        seen.add(pair)
    return atoms


def signature(mol):
    clone = Chem.Mol(mol)
    for atom in clone.GetAtoms():
        atom.SetAtomMapNum(0)
    return Chem.MolToSmiles(Chem.RemoveHs(clone), isomericSmiles=True)


def centers(mol):
    return {str(i + 1): label for i, label in
            Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)}


def indexed_graph(mol):
    atoms = [(a.GetAtomicNum(), a.GetIsotope(), a.GetFormalCharge()) for a in mol.GetAtoms()]
    bonds = sorted((min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                    max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), b.GetBondTypeAsDouble())
                   for b in mol.GetBonds())
    return atoms, bonds


def check_geometry(mol):
    xyz = mol.GetConformer().GetPositions()
    if not np.isfinite(xyz).all():
        raise Review("Non-finite coordinates")
    pt = Chem.GetPeriodicTable()
    radii = np.array([pt.GetRcovalent(a.GetAtomicNum()) for a in mol.GetAtoms()])
    # Broad screening limits, not a substitute for experimental validation.
    nearest, min_ratio, max_ratio = float("inf"), float("inf"), 0.
    for i in range(1, len(xyz)):
        lengths = np.linalg.norm(xyz[:i] - xyz[i], axis=1)
        nearest = min(nearest, float(lengths.min()))
        ratios = lengths / (radii[:i] + radii[i])
        for j in np.flatnonzero(ratios < .65):
            raise Review(f"Clash or compressed bond {int(j)+1}-{i+1}: {lengths[j]:.3f} A")
        for atom in mol.GetAtomWithIdx(i).GetNeighbors():
            j = atom.GetIdx()
            if j < i:
                ratio = float(ratios[j])
                min_ratio, max_ratio = min(min_ratio, ratio), max(max_ratio, ratio)
                if ratio > 1.40:
                    raise Review(f"Stretched bond {j+1}-{i+1}: {lengths[j]:.3f} A")
    return {"closest_A": round(nearest, 5), "bond_ratio_min": round(min_ratio, 5),
            "bond_ratio_max": round(max_ratio, 5)}


def describe(mol):
    mw, logp = Descriptors.MolWt(mol), Crippen.MolLogP(mol)
    hbd, hba = Lipinski.NumHDonors(mol), Lipinski.NumHAcceptors(mol)
    return dict(formula=rdMolDescriptors.CalcMolFormula(mol), charge=Chem.GetFormalCharge(mol),
                mw=round(mw, 4), logp=round(logp, 5), hbd=hbd, hba=hba,
                tpsa_A2=round(rdMolDescriptors.CalcTPSA(mol), 4),
                rotatable=Lipinski.NumRotatableBonds(Chem.RemoveHs(mol)),
                ro5_violations=sum((mw > 500, logp > 5, hbd > 5, hba > 10)))

def optimize(rec, exe, opts, report):
    report.update(warnings=[], review_reasons=[])
    mol = read_structure(rec, exe, report)
    count = mol.GetNumAtoms()
    if rec.kind in ("xyz", "pdb") or (rec.kind == "gjf" and report["warnings"]):
        report["review_reasons"].append("Verify inferred connectivity or atomic charges")
    has_3d = bool(mol.GetNumConformers() and mol.GetConformer().Is3D())
    if has_3d and rec.kind == "mol2" and np.ptp(mol.GetConformer().GetPositions()[:, 2]) < 1e-8:
        has_3d = False
        report["warnings"].append("Flat MOL2 interpreted as 2D")
    if has_3d:
        report["input_geometry"] = check_geometry(mol)
        Chem.AssignStereochemistryFrom3D(mol, replaceExistingTags=True)
    report.update(input_atoms=count, input_smiles=signature(mol), input_centers=centers(mol))
    uncertain = [f"{st.type}:{st.centeredOn+1}" for st in Chem.FindPotentialStereo(mol)
                 if st.specified != Chem.StereoSpecified.Specified]
    if uncertain:
        report["review_reasons"].append("Input stereochemistry unspecified: " + ", ".join(uncertain))
    mol = Chem.AddHs(mol, addCoords=has_3d)
    report.update(atoms=mol.GetNumAtoms(), added_H=mol.GetNumAtoms() - count,
                  bonds=mol.GetNumBonds(), coordinates="input" if has_3d else "ETKDGv3")
    if not has_3d:
        params = AllChem.ETKDGv3()
        params.randomSeed = opts["seed"]
        params.enforceChirality = True
        if AllChem.EmbedMolecule(mol, params) != 0:
            params.useRandomCoords = True
            if AllChem.EmbedMolecule(mol, params) != 0:
                raise Review("Could not generate 3D geometry")
    Chem.AssignStereochemistryFrom3D(mol, replaceExistingTags=True)
    start_smiles = signature(mol)
    if not uncertain and start_smiles != report["input_smiles"]:
        raise Review("Stereochemistry or molecular identity changed while adding H / embedding")
    initial = indexed_graph(mol)
    before = centers(mol)
    for i, value in report["input_centers"].items():
        if value != "?" and before.get(i) != value:
            raise Review("Specified stereocenter lost during 3D preparation")
    report["pre_geometry"] = check_geometry(mol)
    # MMFF changes aromaticity perception in place. Keep the original graph.
    work = Chem.Mol(mol)
    which = opts["forcefield"]
    if which == "auto":
        which = "MMFF94" if AllChem.MMFFHasAllMoleculeParams(work) else "UFF"
        if which == "UFF":
            report["warnings"].append("MMFF94 missing parameters, using UFF")
    report["forcefield"] = which
    if which == "UFF":
        if not AllChem.UFFHasAllMoleculeParams(work):
            raise Review("UFF parameters unavailable")
        ff = AllChem.UFFGetMoleculeForceField(work)
    else:
        props = AllChem.MMFFGetMoleculeProperties(work, mmffVariant=which)
        if props is None:
            raise Review(which + " parameters unavailable")
        ff = AllChem.MMFFGetMoleculeForceField(work, props)
    if ff is None:
        raise Review("Force field construction failed")
    e0 = ff.CalcEnergy()
    status = ff.Minimize(maxIts=opts["max_iters"])
    e1 = ff.CalcEnergy()
    if not all(map(math.isfinite, [e0, e1])):
        raise Review("Non-finite energy")
    report.update(initial_kcal_mol=round(e0, 8), final_kcal_mol=round(e1, 8),
                  converged=status == 0, delta_kcal_mol=round(e1-e0, 8))
    if status != 0 or e1 > e0 + 1e-5:
        raise Review("Minimization did not converge or energy increased")
    mol.RemoveAllConformers()
    mol.AddConformer(Chem.Conformer(work.GetConformer()), assignId=True)
    Chem.AssignStereochemistryFrom3D(mol, replaceExistingTags=True)
    report.update(post_geometry=check_geometry(mol), centers=centers(mol),
                  smiles=signature(mol), **describe(mol))
    if initial != indexed_graph(mol) or start_smiles != report["smiles"] or before != report["centers"]:
        raise Review("Atom order, graph or stereochemistry changed during minimization")
    ids = [r[0] for r in mol2_rows(rec.data)] if rec.kind == "mol2" else list(range(1, count+1))
    report["atom_map"] = [
        {"source_row": i+1 if i < count else None, "source_id": ids[i] if i < count else None,
         "output_row": i+1, "element": a.GetSymbol()}
        for i, a in enumerate(mol.GetAtoms())]
    return mol


def preserve_mol2(data, converted):
    """Only graft optimized XYZ values onto existing explicit-atom MOL2s."""
    rows = mol2_rows(converted)
    head, body = data.split("@<TRIPOS>ATOM", 1)
    block, rest = body.split("@<TRIPOS>", 1)
    n = 0
    lines = []
    for line in block.splitlines():
        if line.strip() and not line.lstrip().startswith("#"):
            fields = list(re.finditer(r"\S+", line))
            xyz = rows[n][2:5]
            line = line[:fields[2].start()] + " ".join(f"{v:>10}" for v in xyz) + line[fields[4].end():]
            n += 1
        lines.append(line)
    if n != len(rows):
        raise Review("MOL2 row count changed")
    return head + "@<TRIPOS>ATOM" + "\n".join(lines) + "\n@<TRIPOS>" + rest


def validate_export(mol, fmt, text, exe, report):
    if fmt == "smi":
        parsed = Chem.MolFromSmiles(text.split()[0])
        if parsed is None or signature(parsed) != signature(mol):
            raise Review("SMILES round-trip mismatch")
        return "identity and stereochemistry only"
    if fmt == "mol2":
        check_mol2_table(text)
        parsed = Chem.MolFromMolBlock(obabel(exe, text, "mol2", "sdf", report), removeHs=False)
    elif fmt == "sdf":
        parsed = Chem.MolFromMolBlock(text, removeHs=False)
    elif fmt == "gjf":
        notes = []
        parsed = read_gjf(text, notes, reference=mol)
        if notes:
            report["warnings"].extend(notes)
    elif fmt == "xyz":
        parsed = Chem.MolFromXYZBlock(text)
    elif fmt == "pdb":
        parsed = Chem.MolFromPDBBlock(text, removeHs=False, sanitize=False, proximityBonding=False)
    else:
        raise ValueError(fmt)
    if parsed is None:
        raise Review(fmt + " output unreadable")
    if [a.GetAtomicNum() for a in mol.GetAtoms()] != [a.GetAtomicNum() for a in parsed.GetAtoms()]:
        raise Review(fmt + " element sequence mismatch")
    if not np.allclose(mol.GetConformer().GetPositions(), parsed.GetConformer().GetPositions(),
                       atol=.00065 if fmt == "pdb" else .00016, rtol=0):
        raise Review(fmt + " coordinates or atom order changed")
    if fmt in ("xyz", "pdb"):
        return "elements and XYZ by row only"
    Chem.AssignStereochemistryFrom3D(parsed, replaceExistingTags=True)
    if (indexed_graph(mol) != indexed_graph(parsed) or signature(parsed) != signature(mol)
            or centers(parsed) != centers(mol)):
        raise Review(fmt + " topology, charge or stereochemistry mismatch")
    return "row order, XYZ, graph, charge and stereo"


def convert(rec, mol, exe, formats, report):
    # Generate an explicit-H, non-canonical intermediate in the input order.
    sdf = Chem.MolToMolBlock(mol) + "$$$$\n"
    outputs = {}
    report["checks"] = {}
    for fmt in formats:
        text = obabel(exe, sdf, "sdf", fmt, report)
        if fmt == "mol2":
            if rec.kind == "mol2" and not report["added_H"]:
                text = preserve_mol2(rec.data, text)
                report["mol2_metadata"] = "input atom IDs, names, charges and bond table preserved"
            else:
                report["mol2_metadata"] = "Open Babel generated atom types/charges, not fitted charges"
        report["checks"][fmt] = validate_export(mol, fmt, text, exe, report)
        outputs[fmt] = text
    return outputs

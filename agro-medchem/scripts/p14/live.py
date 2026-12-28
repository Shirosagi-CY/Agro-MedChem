"""Dock the checked Pyd pair against 3ABV chains B/C/D and select by target H bonds."""
import argparse
import csv
import json
import shutil
import tempfile
from pathlib import Path
from types import SimpleNamespace as NS

import numpy as np
import yaml
from rdkit import Chem

import dock
import analysis
from dock import require, read, save, sha
from chemistry import signature
from stereo_map import stereo, labels, signed, coordinates


TARGETS = {"B:173": ("TRP", "NE1"), "D:91": ("TYR", "OH")}
LIGANDS = ("R-Pyd", "S-Pyd")


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def check_source(mol, original, name):
    require(mol is not None and mol.GetNumAtoms() == 42, "Missing 42-atom structure " + name)
    mol = stereo(mol)
    require(labels(mol) == {"13": name[0]} and signature(mol) == signature(original),
            "Wrong molecule or C13 configuration " + name)
    for a, b in zip(original.GetAtoms(), mol.GetAtoms()):
        ids = [n.GetIdx() for n in a.GetNeighbors()]
        require(a.GetSymbol() == b.GetSymbol() and sorted(ids) == sorted(n.GetIdx() for n in b.GetNeighbors()),
                f"Atom/parent mismatch {name} row {a.GetIdx()+1}")
        if len(ids) == 4:
            require(signed(coordinates(original)[ids]) * signed(coordinates(mol)[ids]) > 0,
                    f"Neighbour permutation {name} row {a.GetIdx()+1}")


def ligands():
    root = Path("P11-Windows/pair-0001")
    job, mols = dock.load_job(root)
    require(job["reference"] == LIGANDS[0] and [m["name"] for m in job["members"]] == list(LIGANDS),
            "Expected Pyd pair with R reference")
    files = {}
    for name, template in zip(LIGANDS, mols):
        path = Path(name + ".mol2")
        check_source(Chem.MolFromMol2File(str(path), removeHs=False), template, name)
        files[path.name] = sha(path)
    return files


def receptor(pdb, dest):
    """Restrict the previously protonated P1.3 snapshot without renumbering or fitting."""
    src = Path("P13-Vina/3ABV")
    parent = read(src / "manifest.json")
    dock.verify_files(src, parent["files"])
    require(sha(pdb) == parent["input_sha256"], "3ABV.pdb does not match P1.3")
    chains = list("BCD")

    def atoms(path):
        return [s for s in path.read_text(encoding="ascii").splitlines()
                if s.startswith("ATOM  ") and s[21] in chains]

    original = {s[6:11].strip(): s for s in atoms(pdb)}
    protein = atoms(src / "protein.pdb")
    recfile = "vina/receptor.vina.pdbqt"
    qt = atoms(src / recfile)
    rows = [r for r in table(src / "atom_map.csv") if r["chain"] in chains]
    residues = {(r["chain"], r["resseq_icode"]) for r in rows}
    heavy = {r["original_serial"] for r in rows if r["original_serial"]}
    require(len(residues) == 479 and len(heavy) == len(protein) == 3751 and len(rows) == len(qt) == 4581,
            "Unexpected mode B receptor inventory")
    require(len(set(r["pdbqt_serial"] for r in rows)) == len(rows), "Duplicate receptor ID")
    require({s[6:11].strip() for s in protein} == heavy and
            all(s[12:54] == original[s[6:11].strip()][12:54] for s in protein),
            "Original PDB numbering or geometry mismatch")
    for line, r in zip(qt, rows):
        require(line[6:11].strip() == r["pdbqt_serial"] and line[12:16].strip() == r["atom"] and
                line[17:20] == r["residue"] and line[21] == r["chain"] and
                line[22:27].strip() == r["resseq_icode"] and line[77:].strip() == r["ad_type"] and
                [float(line[i:i+8]) for i in (30, 38, 46)] == [float(r[k+"_A"]) for k in "xyz"],
                "PDBQT mismatch " + line)
        if r["original_serial"]:
            require(original[r["original_serial"]][12:54] == line[12:54], "Receptor heavy atom changed " + line)
        else:
            require(r["parent_original_serial"] in heavy and r["ad_type"] == "HD",
                    "Missing polar H parent " + line)
    (dest / "vina").mkdir(parents=True)
    lines = []
    for chain in chains:
        lines.extend(s for s in protein if s[21] == chain)
        lines.append("TER")
    save(dest / "protein.pdb", "\n".join(lines + ["END", ""]))
    save(dest / recfile, "\n".join(qt) + "\n")
    analysis.write_table(dest / "atom_map.csv", rows, fields=())
    shutil.copyfile(src / "box.json", dest / "box.json")
    files = {k: sha(dest / k) for k in ["box.json", "protein.pdb", recfile, "atom_map.csv"]}
    save(dest / "manifest.json", dict(receptor="3ABV", chains=chains, mode="B",
         input_sha256=sha(pdb), parent_manifest_sha256=sha(src / "manifest.json"),
         heavy_atoms=len(heavy), polar_H=len(rows)-len(heavy), residues=len(residues),
         protonation="P1.3 retained", files=files))


def audit_pose(folder, name, member, template):
    mol = Chem.SDMolSupplier(str(folder / "pose.sdf"), removeHs=False)[0]
    check_source(mol, template, name)
    atoms = table(folder / "atoms.csv")
    inv = np.argsort(member["mapping"]["row_map"]) + 1
    require(len(atoms) == len(inv) == 42, "Missing atom rows")
    for i, (r, atom) in enumerate(zip(atoms, mol.GetAtoms()), 1):
        require(int(r["member_row"]) == int(r["source_row"]) == int(r["source_id"]) == i and
                int(r["reference_row"]) == inv[i-1] and r["element"] == atom.GetSymbol() and
                (atom.GetSymbol() != "H" or int(r["parent_row"]) == atom.GetNeighbors()[0].GetIdx()+1),
                f"{name} invalid mapping at {i}")
    refs = [int(atoms[i-1]["reference_row"]) for i in (28, 29)]
    require(refs == ([28, 29] if name == "R-Pyd" else [29, 28]), "Unexpected H28/H29 map")
    return refs


def order(row):
    return -row["key_hbonds"], row["score_kcal_mol"], row["pose_id"]


def rank(meta, results):
    flat, _, _, _ = analysis.rank_rows(meta, meta["selection"])
    by_id = {p["id"]: p for p in meta["poses"]}
    spec = analysis.inputs(results.parent)
    require(meta["plan_sha256"] == sha(results.parent / "plan.json") and
            len(spec["tasks"]) == len(meta["tasks"]), "Batch identity or task count changed")
    for task, record in zip(spec["tasks"], meta["tasks"]):
        raw = dock.verified(results.parent, task)
        blocks, path = dock.raw_models(raw, task)
        values = analysis.scores(task, raw, blocks)
        require(task["id"] == record["task"] and record["status"] == "PASS" and
                len(blocks) == record["parsed"] == record["restored"] and
                path.relative_to(results.parent).as_posix() == record["source"] and
                sha(path) == record["sha256"], "Stale collection: " + task["id"])
        for n in blocks:
            p = by_id[task["id"] + f"-m{n:03d}"]
            require(p["score"] == values[n]["score"] and p["seed"] == task["seed"] and
                    p["ligand"] == task["ligand"], "Pose identity mismatch: " + p["id"])
    rec = table(results.parent / "inputs/receptor/atom_map.csv")
    centers = {}
    for k, (res, at) in TARGETS.items():
        match = [r for r in rec if r["chain"]+":"+r["resseq_icode"] == k and
                 r["residue"] == res and r["atom"] == at]
        require(len(match) == 1 and meta["names"][k] == res, "Unmapped target " + k)
        centers[k] = np.array([float(match[0][axis+"_A"]) for axis in "xyz"])
    job, templates = dock.load_job(results.parent / "inputs/jobs/pair-0001")
    selected, ranking = [], []
    for j, name in enumerate(LIGANDS):
        rows = [f for f in flat if f["ligand"] == name]
        for f in rows:
            p = by_id[f["pose_id"]]
            folder = results / "poses" / p["id"]
            refs = audit_pose(folder, name, job["members"][j], templates[j])
            f.update(H28_reference=refs[0], H29_reference=refs[1])
            xyz = np.array([[float(r[axis+"_A"]) for axis in "xyz"]
                            for r in table(folder / "atoms.csv") if r["element"] != "H"])
            for k, (_, at) in TARGETS.items():
                f["bonds_"+k] = sum(b["residue"] == k for b in p["hbonds"])
                f["min_"+k+"_"+at+"_A"] = float(np.linalg.norm(xyz-centers[k], axis=1).min())
            require(sum(f["bonds_"+k] for k in TARGETS) == f["key_hbonds"], "Ranking disagreement")
        good = sorted((f for f in rows if f["eligible"]), key=order)
        require(good, "No eligible poses for " + name)
        winner = good[0]
        for i, f in enumerate(good, 1):
            f.update(target_rank=i, selected=(i == 1))
        ranking.extend(good + [f for f in rows if not f["eligible"]])
        hits = [b for b in by_id[winner["pose_id"]]["hbonds"] if b["residue"] in TARGETS]
        selected.append(dict(**winner, target_bonds=hits, eligible_count=len(good), parsed=len(rows),
                             maximum_before_QC=max(f["key_hbonds"] for f in rows),
                             tied_count=sum(f["key_hbonds"] == len(hits) for f in good),
                             unbonded_targets=[k for k in TARGETS if not winner["bonds_"+k]]))
        print(name, winner["pose_id"], len(hits), "target H bonds", winner["score_kcal_mol"], "kcal/mol")
    return ranking, dict(mode="B", chains=list("BCD"), receptor="3ABV", vina=spec["engines"]["vina"],
        targets=TARGETS, criteria=meta["selection"], box=read(results.parent / "inputs/receptor/box.json"),
        order=["PASS", "target hydrogen bonds DESC", "Vina kcal/mol ASC", "pose ID ASC"],
        count="Distinct donor/acceptor heavy atom pairs. Shortest qualifying H-A per pair.",
        selected=selected)


def run(a):
    require(a.cpu > 0, "Positive --cpu required")
    out = a.out
    batch = out / "batch"
    cfg = dock.config(dock.HERE / "defaults.yaml")
    cfg["inputs"]["receptor"] = str(out / "receptor")
    cfg["scheduling"].update(max_processes=1, cpu_budget=a.cpu)
    cfg["engines"]["vina"].update(cpu=a.cpu, seeds=a.seeds, exhaustiveness=a.exhaustiveness)
    cfg["selection"].update(rank_by="key_hbonds", key_residues=list(TARGETS))
    config_file = out / "config.yaml"
    source = dict(ligands=ligands(), pdb_sha256=sha(a.pdb))
    if a.resume or a.verify:
        stored = dock.config(config_file)
        if a.verify:
            # The whole batch can be moved between Windows and Linux. Source paths
            # are descriptive only when rechecking immutable, hashed snapshots.
            stored["inputs"]["receptor"] = cfg["inputs"]["receptor"]
        require(source == read(out / "source.json") and cfg == stored,
                "Source or settings changed")
    else:
        out.mkdir(parents=True)
        save(out / ".agro-medchem-run.json", dict(stage="P1.4-live"))
        receptor(a.pdb, out / "receptor")
        save(out / "source.json", source)
        save(config_file, yaml.safe_dump(cfg, sort_keys=False))
    if not a.verify:
        rc = dock.prepare(NS(action="plan" if a.plan else "run", config=config_file,
                             out=batch, vina=a.vina, resume=a.resume))
        require(rc == 0, "Incomplete Vina batch")
    if a.plan:
        return
    results = batch / "results"
    if not results.exists() and not a.verify:
        temp = batch / ("collect-" + str(len(list(batch.glob("collect-*")))))
        rc = analysis.collect(NS(batch=batch, config=config_file, name=temp.name, analysis=[]))
        require(rc == 0, "Incomplete reconstruction, see " + str(temp))
        temp.rename(results)
    meta = read(results / "dataset.json")
    require(not meta["errors"] and cfg["selection"] == meta["selection"] and
            sha(results / "dataset.json") == (results / "dataset.sha256").read_text().strip(),
            "Invalid or stale analysis")
    dock.verify_files(results, meta["files"])
    rows, summary = rank(meta, results)
    ids = [w["pose_id"] for w in summary["selected"]]
    dest = results / "chosen"
    if not dest.exists() and not a.verify:
        analysis.offline(NS(action="export", results=results, name="chosen", pose=ids,
                            preview=False, choice=None, qm=ids[0], automatic=True))
    require(read(dest / "handoff.json") == analysis.handoff(results, meta, ids, True, ids[0]),
            "Changed handoff")
    for pid in ids:
        for k in ("pose.sdf", "atoms.csv", "pose.json"):
            require(sha(dest / "selected" / pid / k) == sha(results / "poses" / pid / k),
                    "Export mismatch " + pid)
    with tempfile.TemporaryDirectory() as tmp:
        ranked = Path(tmp) / "ranking.csv"
        analysis.write_table(ranked, rows, ("pose_id", "ligand", "target_rank", "selected"))
        if not (out / "ranking.csv").exists() and not a.verify:
            shutil.copyfile(ranked, out / "ranking.csv")
        require(sha(ranked) == sha(out / "ranking.csv"), "Changed ranking")
    summary.update(handoff_sha256=sha(dest / "handoff.json"), ranking_sha256=sha(out / "ranking.csv"),
                   dataset_sha256=sha(results / "dataset.json"))
    if (out / "selection.json").exists() or a.verify:
        require(read(out / "selection.json") == json.loads(json.dumps(summary, allow_nan=False)),
                "Changed selection")
    else:
        save(out / "selection.json", summary)
    print("Confirmed by automatic ranking", dest / "handoff.json")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--pdb", type=Path, default=Path("3ABV.pdb"))
    parser.add_argument("--vina")
    parser.add_argument("--cpu", type=int, default=4)
    parser.add_argument("--seeds", type=int, nargs="+", default=[20261, 20262, 20263])
    parser.add_argument("--exhaustiveness", type=int, default=20)
    stage = parser.add_mutually_exclusive_group()
    stage.add_argument("--plan", action="store_true")
    stage.add_argument("--resume", action="store_true")
    stage.add_argument("--verify", action="store_true")
    run(parser.parse_args())

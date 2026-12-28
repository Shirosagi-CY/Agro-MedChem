"""Audit accepted AND rejected B173/D91 hydrogen-bond geometries in the Pyd case."""
import argparse
import math
import shutil
import tempfile
from pathlib import Path

import numpy as np

import dock
import analysis
from dock import require, read, sha
from spatial import ACCEPTORS


def xyz(row):
    return np.array([float(row[k + "_A"]) for k in "xyz"])


def geometry(d, h, a, selection):
    """Independent check with atan2, preserving unrounded geometry at each cutoff."""
    v, w = d - h, a - h
    da = float(np.linalg.norm(d-a))
    ha = float(np.linalg.norm(w))
    angle = math.degrees(math.atan2(float(np.linalg.norm(np.cross(v, w))), float(v @ w)))
    fails = []
    if da > selection["donor_acceptor_A"]:
        fails.append("D-A")
    if ha > selection["hydrogen_acceptor_A"]:
        fails.append("H-A")
    if min(ha, float(np.linalg.norm(v))) < 1.e-6 or angle < selection["min_DHA_deg"]:
        fails.append("D-H-A")
    return dict(DA_A=da, HA_A=ha, DHA_deg=angle, failed_criteria=" ".join(fails))


def audit(out, verify=False):
    from live import TARGETS, table
    results = out / "batch/results"
    analysis.inputs(results.parent)
    meta = read(results / "dataset.json")
    require(sha(results / "dataset.json") == (results / "dataset.sha256").read_text().strip(),
            "Changed P1.4 dataset")
    dock.verify_files(results, meta["files"])
    opts = meta["selection"]
    require(opts["key_residues"] == list(TARGETS), "Wrong residue selection")
    summary = read(out / "selection.json")
    require(summary["dataset_sha256"] == sha(results / "dataset.json") and
            summary["handoff_sha256"] == sha(results / "chosen/handoff.json"),
            "Selection from another batch")
    chosen = {q["pose_id"] for q in read(results / "chosen/handoff.json")["md"]}
    rows = table(results.parent / "inputs/receptor/atom_map.csv")
    targets = [r for r in rows if r["chain"] + ":" + r["resseq_icode"] in TARGETS]
    protein = {r["original_serial"]: r for r in targets if r["original_serial"]}
    donors = [(protein[h["parent_original_serial"]], h) for h in targets if h["ad_type"] == "HD"]
    records = []
    for pose in meta["poses"]:
        atoms = table(results / "poses" / pose["id"] / "atoms.csv")
        require(not any(r["ad_type"] == "HD" for r in atoms),
                "This audit is restricted to the donor-free Pyd pair")
        acceptors = [r for r in atoms if r["ad_type"] in ACCEPTORS]
        require(len(acceptors) == 3, "Unexpected acceptor inventory")
        expected = {(b["protein_serial"], str(b["ligand_row"])): b for b in pose["hbonds"]
                    if b["residue"] in TARGETS}
        actual = {}
        for d, h in donors:
            for a in acceptors:
                rec = dict(pose_id=pose["id"], selected=pose["id"] in chosen,
                           status=pose["status"], ligand=pose["ligand"],
                           residue=d["chain"] + ":" + d["resseq_icode"], amino_acid=d["residue"],
                           donor=d["atom"], donor_PDB=d["original_serial"],
                           donor_PDBQT=d["pdbqt_serial"], hydrogen=h["atom"], H_PDBQT=h["pdbqt_serial"],
                           acceptor=a["pdbqt_name"], member_row=a["member_row"],
                           reference_row=a["reference_row"], counted=False,
                           **geometry(xyz(d), xyz(h), xyz(a), opts))
                records.append(rec)
                key = (rec["donor_PDBQT"], rec["member_row"])
                if not rec["failed_criteria"] and (key not in actual or rec["HA_A"] < actual[key]["HA_A"]):
                    actual[key] = rec
        require(set(actual) == set(expected), "Target classification mismatch " + pose["id"])
        for k, rec in actual.items():
            ref = expected[k]
            require(rec["H_PDBQT"] == str(ref["H_id"]) and
                    all(abs(ref[v]-rec[v]) < 1.e-7 for v in ("DA_A", "HA_A", "DHA_deg")),
                    "Target coordinates disagree " + pose["id"])
            rec["counted"] = True
    dest = out / "target_geometry.csv"
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / dest.name
        analysis.write_table(path, records)
        if not dest.exists() and not verify:
            shutil.copyfile(path, dest)
        # Linux and Windows libm can differ by a few ulps for atan2 or sqrt.
        # IDs, criteria flags, and the counted bond set must still agree exactly.
        stored, calculated = table(dest), table(path)
        numeric = {"DA_A", "HA_A", "DHA_deg"}
        require(len(stored) == len(calculated) and all(
            old.keys() == new.keys() and all(
                math.isclose(float(value), float(old[k]), rel_tol=0., abs_tol=1.e-10)
                if k in numeric else value == old[k] for k, value in new.items())
            for old, new in zip(stored, calculated)), "Geometry report changed")
    print("Audited", len(records), "D-H-A geometries", dest)
    for r in records:
        if r["selected"] and (r["counted"] or (r["DA_A"] <= opts["donor_acceptor_A"])):
            print(r["ligand"], r["residue"], r["donor"], r["acceptor"],
                  "D-A=%.3f H-A=%.3f angle=%.1f" % (r["DA_A"], r["HA_A"], r["DHA_deg"]),
                  "COUNTED" if r["counted"] else "FAILED " + r["failed_criteria"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="Completed live.py batch root")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    audit(args.out, args.verify)

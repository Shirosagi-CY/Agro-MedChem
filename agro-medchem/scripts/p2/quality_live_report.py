"""Read-only GROMACS run quality report for runner_live_md serial 3ABV/Pyd batches."""
import argparse
import csv
import html
import json
import math
import os
import re
import shutil
import subprocess
import tempfile
import time
from datetime import datetime
from pathlib import Path

import numpy as np

import runner_live_md as run
from assets_live_md import N, NPROT, MEMBERS, read, save, sha, table, require
from poses import csvrows
from energy_live_md import xvg, temperature_check


SCHEMA = "3abv-run-quality-1"
SYNTHETIC = "3abv-quality-fixture-1"
TGROUP = ("Temperature", "T-Protein_LIG", "T-Water_and_ions")
UNITS = {"Temperature":"K", "T-Protein_LIG":"K", "T-Water_and_ions":"K",
         "Pressure":"bar", "Density":"kg/m3", "Volume":"nm3", "Potential":"kJ/mol"}
FATAL = re.compile(r"LINCS WARNING|constraint error|fatal error|could not be settled|non-finite|"
                   r"segmentation fault|CUDA error|(?:^|\s)[+-]?(?:nan|inf(?:inity)?)(?:$|\s)", re.I)
FLOAT = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][+-]?\d+)?"


def numerical_failure(line):
    # GROMACS prints this dielectric setting even with PME. Numeric outputs,
    # including every other occurrence of Inf, must still pass the checks.
    return bool(FATAL.search(line) and not re.fullmatch(r"\s*epsilon-rf\s*=\s*inf\s*",line,re.I))


def columns(stage):
    keys = ["Potential", "Temperature", "Pressure"]
    if stage != "nvt":
        keys.extend(["Density", "Volume"])
    return ["time_ps", *keys, *TGROUP[1:]]


def text(path):
    return path.read_text(encoding="utf-8", errors="replace") if path.is_file() else ""


def write_rows(path, rows, fields):
    with path.open("x", encoding="utf-8-sig", newline="") as fp:
        writer = csv.DictWriter(fp, fields)
        writer.writeheader()
        writer.writerows(rows)


def extract(gmx, wd, stage, dest, keys):
    edr = (wd/(stage+".edr")).resolve()
    require(edr.is_file(), "No EDR to extract")
    output = dest/"extracted.xvg"
    cmd = [str(gmx), "energy", "-f", str(edr), "-o", output.name, "-xvg", "xmgrace"]
    response = subprocess.run(cmd, cwd=dest, env=dict(os.environ, LC_ALL="C", OMP_NUM_THREADS="1",
                                GMX_MAXBACKUP="-1"), input="\n".join([*keys[1:], "0", ""]).encode(),
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=600)
    log = response.stdout.decode("utf-8", "replace")
    save(dest/"gmx-energy.log", log)
    require(response.returncode == 0 and not re.search(r"fatal error|incomplete frame|truncated", log, re.I),
            "Energy extraction failed, inspect gmx-energy.log")
    return xvg(output, keys, require_legend=True)


def drift(arr, stage, p):
    keys = columns(stage)
    first, last = run.step_clock(p)
    expected = np.arange(first, last+1, p["nstenergy"])*p["dt"]
    require(arr.shape == (len(expected), len(keys)) and len(arr) >= 10 and
            np.isfinite(arr).all() and np.max(np.abs(arr[:, 0]-expected)) < .02 and
            (np.diff(arr[:, 0]) > 0).all(), "Incomplete, duplicated or off-grid energy samples")
    tail = arr[len(arr)//2:]
    segments = np.array_split(tail, 5)
    block = np.array([v.mean(axis=0) for v in segments])
    means = tail.mean(axis=0)
    change = block[-1] - block[0]
    issues, notes = [], []
    t = tail[:, 0] / 1000.
    center = t-t.mean()
    stats = {}
    for j, k in enumerate(keys[1:], 1):
        v = tail[:, j]
        stats[k] = dict(unit=UNITS[k], mean=float(means[j]), sd=float(v.std()), relative_change_pct=None, half_change_K=None,
                        first_block=float(block[0,j]), last_block=float(block[-1,j]),
                        block_change=float(change[j]), slope_per_ns=float(center@(v-v.mean())/(center@center)),
                        block_se=float(block[:,j].std(ddof=1)/np.sqrt(5)),
                        low=float(v.min()), high=float(v.max()))
    for k in TGROUP:
        decision = temperature_check(stage,tail[:,keys.index(k)],stats[k]["block_change"])
        stats[k]["half_change_K"] = decision["half_change_K"]
        if decision["transient"]:
            notes.append("intermediate_temperature_block_contrast:"+k)
        if not decision["ok"]:
            issues.append("temperature_or_drift:"+k)
    if abs(stats[TGROUP[1]]["mean"]-stats[TGROUP[2]]["mean"]) >= 2.:
        issues.append("temperature_groups_diverged")
    if stage != "nvt":
        if (not 850 < stats["Density"]["mean"] < 1200 or
                (arr[:, [keys.index("Density"), keys.index("Volume")]] <= 0).any()):
            issues.append("density_or_volume_invalid")
        for k in ("Density", "Volume"):
            val = stats[k]
            val["relative_change_pct"] = 100*val["block_change"]/val["mean"] if val["mean"] else None
            limit = 1. if stage == "npt1" else .5
            if val["relative_change_pct"] is None or abs(val["relative_change_pct"]) >= limit:
                issues.append(k+"_drift")
        if stage in ("npt", "npt3", "prod"):
            se = stats["Pressure"]["block_se"]
            offset = abs(stats["Pressure"]["mean"]-1.)
            if offset > max(5., 2.*se) or se > 5.:
                notes.append("pressure_block_uncertainty")
            if offset >= max(15., 4.*se):
                issues.append("persistent_pressure_offset")
    return dict(samples=len(arr), start_ps=float(arr[0,0]), end_ps=float(arr[-1,0]),
                evaluated_from_ps=float(tail[0,0]), diagnostics=stats, issues=issues, notes=notes,
                blocks=[dict(block=i+1, valid=len(v), start_ps=float(v[0,0]), last_ps=float(v[-1,0]),
                             **{k: float(block[i,j]) for j, k in enumerate(keys[1:], 1)})
                        for i, v in enumerate(segments)])


def atom_label(wd, serial, count):
    require(1 <= serial <= count, "Fmax outside system")
    with (wd/"system.gro").open(encoding="ascii") as gro:
        next(gro)
        require(int(next(gro)) == count, "GRO inventory changed")
        for _ in range(serial):
            line = next(gro)
    require(int(line[15:20]) == serial % 100000, "Wrapped GRO serial mismatch")
    atom, residue = line[10:15].strip(), line[5:10].strip()
    data = dict(system_row=serial, dump_index=serial-1, gro_serial=int(line[15:20]), atom=atom,
                residue=residue, resid=int(line[:5]), chain="", member_row="", reference_row="",
                parent_system="", pdb_serial="")
    if serial <= NPROT:
        row = csvrows(wd/"protein-map.csv")[serial-1]
        require(int(row["system_row"]) == serial and row["atom"] == atom and
                row["residue"] == residue, "Wrong protein force atom")
        data.update({k: row[k] for k in ("chain", "resid", "parent_system", "pdb_serial")})
    elif serial <= N:
        row = csvrows(wd/"charge-map.csv")[serial-NPROT-1]
        require(int(row["system_row"]) == serial and int(row["member_row"]) == serial-NPROT and
                row["atom"] == atom and row["molecule"] == wd.name, "Wrong ligand force atom")
        data.update(chain="L", member_row=int(row["member_row"]), reference_row=int(row["reference_row"]),
                    parent_system=NPROT+int(row["parent_row"]) if row["parent_row"] else "")
        if serial in (NPROT+28, NPROT+29):
            expected = serial-NPROT if wd.name == "R-Pyd" else 57-(serial-NPROT)
            require(data["reference_row"] == expected and data["parent_system"] == NPROT+9,
                    "Wrong H28/H29 parent or mirror mapping")
    data["site"] = f"{data['chain'] or 'solvent'}:{data['residue']}{data['resid']}:{atom}"
    return data


def minimization(log, console, wd, stage, p, n, dest, gmx):
    raw = log+"\n"+console
    f = re.findall(r"Maximum force\s*=\s*("+FLOAT+r")\s+on atom\s+(\d+)", raw)
    e = re.findall(r"Potential Energy\s*=\s*("+FLOAT+r")", raw)
    steps = re.findall(r"(?:in|after)\s+(\d+)\s+steps", raw)
    require(f and e, "Missing final EM force or energy")
    value, atom = float(f[-1][0]), int(f[-1][1])
    require(np.isfinite(value) and np.isfinite(float(e[-1])) and value >= 0, "Invalid EM summary")
    limit = p["emtol"]
    issues = []
    if value > limit or re.search(r"did not (?:reach|converge)|converged to machine precision",raw,re.I):
        issues.append("EM_force_not_converged")
    trials = []
    pattern = (r"Step=\s*(\d+),[^\r\n]*?Epot=\s*("+FLOAT+r")\s+Fmax=\s*("+FLOAT+
               r"),\s*atom=\s*(\d+)")
    for step, potential, fmax, site in re.findall(pattern, console):
        trials.append(dict(step=int(step), potential_kJ_mol=float(potential), max_force=float(fmax),
                           max_force_atom=int(site)))
    if trials:
        table(dest/"trials.csv", trials)
    initial = trials[0]["potential_kJ_mol"] if trials else None
    if gmx:
        arr = extract(gmx, wd, stage, dest, ["edr_index", "Potential"])
        initial = float(arr[0,1])
        np.savetxt(dest/"em-energy.csv", arr, fmt="%.12g", header="edr_index,potential_kJ_mol",
                   delimiter=",", comments="")
    final = float(e[-1])
    if initial is not None and final > initial + max(.01, abs(initial)*1.e-5):
        issues.append("EM_potential_increase")
    return dict(max_force=value, max_force_atom=atom, force_limit=limit, final_atom=atom_label(wd,atom,n),
                potential_kJ_mol=final, initial_kJ_mol=initial, change_kJ_mol=final-initial if initial is not None else None,
                steps=int(steps[-1]) if steps else None, samples=len(trials), issues=issues,
                notes=[] if trials or gmx else ["no_EM_trace_only_endpoint"])


def performance(log, stage, p, events):
    # Only compute interval throughput where the log carries timestamps and steps.
    start, end = run.step_clock(p)
    dt = p.get("dt", .002)
    points, intervals = [], []
    for line in log.splitlines():
        m = re.search(r"Writing checkpoint,\s*step\s+(\d+)\s+at\s+(.+)$", line)
        if m:
            try:
                t = datetime.strptime(m[2].strip(), "%a %b %d %H:%M:%S %Y")
            except ValueError:
                continue
            points.append((int(m[1]), t))
    for (a, t), (b, u) in zip(points, points[1:]):
        seconds = (u-t).total_seconds()
        if start <= a < b <= end and seconds > 0:
            intervals.append(dict(stage=stage, source="checkpoint_wall", step=b,
                                  stage_ps=(b-start)*dt, elapsed_s=seconds, ns_day=(b-a)*dt*86.4/seconds))
    summary = re.findall(r"(?m)^\s*Performance:\s*("+FLOAT+r")", log)
    if summary and float(summary[-1]) > 0:
        intervals.append(dict(stage=stage, source="mdrun_summary", step=end,
                              stage_ps=(end-start)*dt, elapsed_s="", ns_day=float(summary[-1])))
    elif not intervals:
        begun = [v["unix"] for v in events if v["event"] == "RUN"]
        ended = [v["unix"] for v in events if v["event"] == "VERIFIED"]
        if len(begun)==1 and ended and ended[-1]>begun[0]:
            elapsed = ended[-1]-begun[0]
            intervals.append(dict(stage=stage, source="wall_including_validation", step=end,
                                  stage_ps=(end-start)*dt, elapsed_s=elapsed,
                                  ns_day=(end-start)*dt*86.4/elapsed))
    return intervals



def check_pass(wd, stage, spec, signature, receipt, previous, p, events):
    require(receipt["stage"] == stage and receipt["member"] == wd.name and
            receipt["signature"] == signature, "Wrong stage receipt")
    report = receipt["report"]
    files = report["files"]
    needed = [".gro", ".log", ".edr", ".tpr"]
    if not stage.startswith("em"):
        needed.extend((".xtc", ".cpt"))
    require(all(stage+ext in files for ext in needed), "Missing required output digest")
    for name, digest in files.items():
        require(Path(name).name == name and run.digest(wd/name) == digest, "Changed accepted file "+name)
    require(report["endpoint"]["ligand_cip_and_local_order"] and
            report["endpoint"]["sha256"] == files[stage+".gro"], "Endpoint order not confirmed")
    compiled = read(wd/(stage+"-compiled.json"))
    inp = compiled["inputs"]
    source = (previous or "system")+".gro"
    require(compiled["tpr"] == files[stage+".tpr"] and inp["signature"] == signature and
            inp["source"] == sha(wd/source) and inp["stage"] == stage and inp["mdp"] == sha(wd/(stage+".mdp")),
            "Changed compile signature, TPR, restraints or coordinate source")
    if p["continuation"] == "yes":
        h = sha(wd/(previous+".cpt"))
        require(inp["cpt"] == h == compiled["checks"]["inheritance"]["source_cpt_sha256"],
                "Changed checkpoint inheritance")
    marks = [v for v in events if v["event"] == "VERIFIED"]
    require(marks and marks[-1]["sha256"] == sha(wd/(stage+"-pass.json")), "Missing VERIFIED event")
    if not stage.startswith("em"):
        start, end = run.step_clock(p)
        tr = report["trajectory"]
        require(report["checkpoint"]["step"] == end and
                report["checkpoint"]["sha256"] == files[stage+".cpt"] and
                tr["atoms"] == spec["assembly"]["total_atoms"] and
                tr["frames"] == (end-start)//p["nstxout-compressed"]+1 and
                tr["sha256"] == files[stage+".xtc"], "Changed endpoint or trajectory metadata")
        require(report["energy"]["columns"] == columns(stage) and
                report["energy"]["sha256"] == run.digest(wd/(stage+"-energy.xvg")),
                "Energy file no longer matches runner receipt")
    return report


def assess(wd, spec, stage, previous, dest, signature, events, gmx, synthetic):
    p = spec["protocol"][stage]["mdp"]
    seal = wd/(stage+"-pass.json")
    done = seal.is_file() and not synthetic
    log = text(wd/(stage+".log"))
    console = text(wd/(stage+"-run.stdout"))
    q = dict(stage=stage, member=wd.name, status="PENDING", runner_verified=False,
             issues=[], notes=[], resumes=sum(v["event"] == "RESUME" for v in events))
    if not log and not done and not console and not events:
        return q
    dest.mkdir()
    try:
        if not synthetic:
            require("SYNTHETIC" not in log+console, "Synthetic data tagged as production")
        require(log, "Missing stage log")
        flags = [v.strip()[:260] for v in (log+"\n"+console).splitlines() if numerical_failure(v)]
        if flags:
            q["issues"].append("numerical_failure")
            q["numerical_messages"] = flags[:20]
        if events and events[-1]["event"] == "HOLD":
            q["issues"].append("runner_hold")
            q["hold"] = events[-1].get("error","")
        if not synthetic and "Finished mdrun" not in log:
            if not done and not q["issues"]:
                q["status"] = "IN_PROGRESS"
                return q
            q["issues"].append("log_unfinished")
        report = check_pass(wd, stage, spec, signature, read(seal), previous, p, events) if done else None
        q["runner_verified"] = bool(report)
        if not synthetic and not done:
            q["issues"].append("missing_runner_receipt")
        if stage.startswith("em"):
            measurement = minimization(log, console, wd, stage, p, spec["assembly"]["total_atoms"], dest, gmx)
            if report:
                require(all(math.isclose(report[k], measurement[k], rel_tol=1.e-8, abs_tol=1.e-7)
                            for k in ("max_force", "max_force_atom", "potential_kJ_mol")),
                        "Final EM log changed")
        else:
            keys = columns(stage)
            cached = wd/(stage+"-energy.xvg")
            if gmx:
                arr = extract(gmx, wd, stage, dest, keys)
                if cached.is_file():
                    raw = xvg(cached, keys)
                    if arr.shape != raw.shape or not np.allclose(arr, raw, atol=.002, rtol=1.e-7):
                        q["issues"].append("EDR_and_runner_columns_or_values_disagree")
                q["source"] = "EDR"
            else:
                arr = xvg(cached, keys)
                q["source"] = "synthetic_XVG" if synthetic else "runner_XVG"
            measurement = drift(arr, stage, p)
            np.savetxt(dest/"energy.csv", arr, fmt="%.12g", delimiter=",",
                       header=",".join(keys), comments="")
            table(dest/"last-half-blocks.csv", measurement["blocks"])
            table(dest/"drift.csv", [dict(term=k, **v) for k,v in measurement["diagnostics"].items()])
            perf = performance(log, stage, p, events)
            if perf:
                table(dest/"performance.csv", perf)
            measurement["performance"] = perf
            if report:
                thermo = report["energy"]
                require(thermo["samples"] == len(arr), "Wrong number of EDR samples")
                if not all(math.isclose(d["mean"],thermo["last_half_mean"][k],rel_tol=1.e-7,abs_tol=.002)
                           and math.isclose(d["block_change"],thermo["block_change"][k],rel_tol=1.e-7,abs_tol=.002)
                           for k,d in measurement["diagnostics"].items()):
                    q["issues"].append("runner_thermodynamics_disagree")
        for key in ("issues","notes"):
            q[key].extend(measurement.pop(key))
        q.update(measurement)
        q["status"] = "HOLD" if q["issues"] else "REVIEW" if q["notes"] else "TEST_OK" if synthetic else "PASS"
    except (ValueError, RuntimeError, KeyError, OSError, IndexError, StopIteration, subprocess.SubprocessError) as e:
        q["status"] = "HOLD"
        q["issues"].append(str(e) or type(e).__name__)
    return q


def provenance(root, doc, gmx, synthetic):
    if synthetic:
        require(doc.get("schema") == SYNTHETIC and doc.get("synthetic_only") is True and
                gmx is None, "Use explicitly labelled test files and omit --gmx in preview")
        return None
    require(doc["schema"] == run.SCHEMA and not doc.get("synthetic_only"), "Expected live-md assembly")
    run.verify(root, doc)
    signature = dict(evidence=sha(root/"evidence.json"), gromacs=doc["gromacs"]["sha256"])
    if gmx:
        require(gmx.is_file() and sha(gmx)==signature["gromacs"], "Use the verified assembly GROMACS binary")
    approval = root/"review-used.json"
    if approval.is_file():
        run.approved(doc, root/"evidence.json", approval)
        signature["review"] = sha(approval)
    else:
        require(not any(root.glob("*/*-pass.json")), "Missing review for completed stages")
    return signature


def collect(root, out, gmx, synthetic):
    doc = read(root/"evidence.json")
    require(tuple(doc["members"]) == MEMBERS, "Need both R-Pyd and S-Pyd")
    signature = provenance(root, doc, gmx, synthetic)
    history = []
    raw = text(root/"events.jsonl")
    lines = raw.splitlines()
    for j, line in enumerate(lines):
        if not line.strip():
            continue
        try:
            history.append(json.loads(line))
        except json.JSONDecodeError:
            require(j == len(lines)-1 and not raw.endswith("\n"), "Malformed event history")
    rows, details, summaries, forces = [], {}, [], []
    for name in MEMBERS:
        wd = root/name
        folder = out/name
        folder.mkdir()
        member = doc["members"][name]
        entries = details[name] = {}
        previous = None
        clean = True
        for stage in member["protocol"]:
            require(stage in ("em1","em2","em3","nvt","npt1","npt2","npt3","npt","prod"),
                    "Unknown GROMACS stage")
            subset = [v for v in history if v["member"]==name and v["stage"]==stage]
            q = assess(wd, member, stage, previous, folder/stage, signature, subset, gmx, synthetic)
            if q["status"] in ("PASS","REVIEW","TEST_OK") and not clean:
                q["issues"].append("preceding_stage_incomplete")
                q["status"] = "HOLD"
            clean = clean and q["status"] in ("PASS","REVIEW","TEST_OK")
            entries[stage] = q
            previous = stage
            if (folder/stage).is_dir():
                save(folder/stage/"assessment.json", q)
            rows.append(dict(member=name, stage=stage, mode="SYNTHETIC" if synthetic else "LIVE",
                             status=q["status"], runner_verified=q["runner_verified"], resumes=q["resumes"],
                             samples=q.get("samples",""), issues=" | ".join(q["issues"]), notes=" | ".join(q["notes"])))
            if "final_atom" in q:
                forces.append(dict(member=name, stage=stage, max_force=q["max_force"], limit=q["force_limit"],
                                   potential_kJ_mol=q["potential_kJ_mol"], **q["final_atom"]))
            for term, values in q.get("diagnostics", {}).items():
                summaries.append(dict(member=name, stage=stage, term=term, **values))
    table(out/"summary.csv", rows)
    if summaries:
        write_rows(out/"thermodynamics.csv", summaries, list(dict.fromkeys(k for r in summaries for k in r)))
    if forces:
        table(out/"force-atoms.csv", forces)
    states = {v["status"] for v in rows}
    status = ("HOLD" if "HOLD" in states else "INCOMPLETE" if states & {"PENDING", "IN_PROGRESS"}
              else "REVIEW" if "REVIEW" in states else "TEST_OK" if synthetic else "PASS")
    return dict(schema=SCHEMA, status=status, synthetic=synthetic, route=doc["route"],
                evidence_sha256=sha(root/"evidence.json"), signature=signature, members=details)


def plot(root, report):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    colors = ("#00786a", "#b75420", "#345d94", "#856591", "#405267")
    ink = "#233b55"

    def panel(ax, title, y):
        ax.set_title(title, fontsize=10.5, color=ink, loc="left", fontweight="bold", pad=7)
        ax.set_ylabel(y, fontsize=9)
        from publication_axes import numeric_y
        numeric_y(ax)
        ax.set_axisbelow(True)
        ax.margins(x=.02)
        ax.tick_params(labelsize=8.4)
        ax.ticklabel_format(axis="y", style="plain", useOffset=False)
        for k in ("top", "right"):
            ax.spines[k].set_visible(False)

    def emit(fig, label, dest):
        banner = "SYNTHETIC TEST" if report["synthetic"] else "GROMACS"
        fig.suptitle(f"{banner}    |    3ABV + {name}    |    {label}",
                     fontweight="bold", fontsize=13.5, color=ink)
        pdf.savefig(fig, dpi=260, bbox_inches="tight")
        fig.savefig(folder/(dest+".png"), dpi=300, bbox_inches="tight")
        plt.close(fig)

    with PdfPages(root/"quality.pdf") as pdf:
        if not any("final_atom" in v or "diagnostics" in v
                   for data in report["members"].values() for v in data.values()):
            fig = plt.figure(figsize=(8,3))
            fig.text(.08,.66,"3ABV / Pyd    ·    "+report["status"],color=ink,weight="bold",size=14)
            fig.text(.08,.38,"No finished stages with readable data. See summary.csv for the stage status.")
            pdf.savefig(fig)
            plt.close(fig)
        for name, data in report["members"].items():
            folder = root/name
            if not any("final_atom" in v or "diagnostics" in v for v in data.values()):
                continue
            fig, axes = plt.subplots(2, 2, figsize=(11.8,7.), constrained_layout=True)
            ax = axes[0,0]
            panel(ax, "Maximum force and convergence limit", "kJ mol⁻¹ nm⁻¹")
            em = [k for k,v in data.items() if "final_atom" in v]
            if em:
                positions = np.arange(len(em))
                ratio = [data[k]["max_force"] <= data[k]["force_limit"] for k in em]
                ax.bar(positions, [data[k]["max_force"] for k in em], width=.54,
                       color=[colors[0] if ok else colors[1] for ok in ratio])
                ax.scatter(positions, [data[k]["force_limit"] for k in em], color=ink, marker="_",
                           s=700, lw=2.5, label="Limit")
                ax.set_xticks(positions)
                ax.set_xticklabels([k.upper()+"\n"+data[k]["final_atom"]["site"] for k in em])
                ax.legend(frameon=False, fontsize=8.5)
            else:
                ax.text(.5,.5,"No EM endpoint",transform=ax.transAxes,ha="center")
            ax = axes[0,1]
            panel(ax, "Potential change within each EM stage", "Δ potential (kJ/mol)")
            for j, k in enumerate(em):
                tr, energy = folder/k/"trials.csv", folder/k/"em-energy.csv"
                if tr.is_file():
                    series = np.array([float(r["potential_kJ_mol"]) for r in csvrows(tr)])
                elif energy.is_file():
                    series = np.loadtxt(energy, delimiter=",",skiprows=1,ndmin=2)[:,1]
                else:
                    continue
                ax.plot(np.arange(len(series)), series-series[0], color=colors[j], lw=1.4,
                        label=k.upper(), marker="o" if len(series)<25 else None, ms=3.)
            ax.set_xlabel("Recorded sample index", fontsize=9)
            if ax.lines:
                ax.legend(frameon=False, fontsize=8.5)
            else:
                ax.text(.5, .5, "No energy trace", transform=ax.transAxes, ha="center")
            ax = axes[1,0]
            panel(ax, "Stage throughput", "ns/day")
            stages = [(k,v["performance"][-1]) for k,v in data.items() if v.get("performance")]
            if stages:
                ax.bar([k.upper() for k, v in stages], [v["ns_day"] for k, v in stages],color=colors[2])
            else:
                ax.text(.5,.5,"No timing records",transform=ax.transAxes,ha="center")
            ax = axes[1,1]
            points = [r for r in data.get("prod",{}).get("performance",[]) if r["source"]=="checkpoint_wall"]
            equilibrated = [k for k,v in data.items() if "diagnostics" in v and k!="prod"]
            if points:
                panel(ax, "Production checkpoint intervals", "ns/day")
                ax.plot([v["stage_ps"]/1000 for v in points], [v["ns_day"] for v in points],
                        color=colors[0], marker=".", ms=4, lw=1.1)
                ax.set_xlabel("Production time (ns)", fontsize=9)
            elif equilibrated:
                panel(ax, "Temperature groups   ·   last-half means ± block SE", "K")
                positions = np.arange(len(equilibrated))
                for j,k in enumerate(TGROUP[1:]):
                    stats = [data[s]["diagnostics"][k] for s in equilibrated]
                    ax.errorbar(positions+(j-.5)*.17,[v["mean"] for v in stats],
                                yerr=[v["block_se"] for v in stats],fmt="o",ms=5,capsize=3,
                                color=colors[j],label=k[2:].replace("_"," "))
                ax.set_xticks(positions)
                ax.set_xticklabels([k.upper() for k in equilibrated])
                ax.set_xlim(-.5,len(equilibrated)-.5)
                ax.margins(y=.28)
                ax.legend(loc="upper right",frameon=False,fontsize=8.0,ncol=2)
            else:
                ax.axis("off")
            emit(fig, "Minimization and throughput", "minimization-performance")
            for prod in (False, True):
                stages = [k for k,v in data.items() if "diagnostics" in v and (k=="prod")==prod]
                if not stages:
                    continue
                fig, axes = plt.subplots(3,2,figsize=(11.8,9.6),constrained_layout=True)
                terms = (("Temperature","Temperature","K"),("groups","Coupling groups","K"),
                         ("Pressure","Pressure","bar"),("Potential","Potential energy","kJ/mol"),
                         ("Density","Density","kg/m³"),("Volume","Box volume","nm³"))
                for ax, (k,label,unit) in zip(axes.ravel(),terms):
                    panel(ax, label, unit)
                scale = 1000. if prod else 1.
                for j,s in enumerate(stages):
                    a = np.loadtxt(folder/s/"energy.csv",skiprows=1,delimiter=",",ndmin=2)
                    cols = columns(s)
                    t = (a[:,0]-data[stages[0]]["start_ps"])/scale
                    for ax, (key,title,unit) in zip(axes.ravel(),terms):
                        keys = TGROUP[1:] if key=="groups" else (key,)
                        for h, k in enumerate(keys):
                            if k not in cols:
                                continue
                            y = a[:,cols.index(k)]
                            col = colors[h] if key=="groups" else colors[j]
                            tag = (k[2:] if not j else "_nolegend_") if key=="groups" else s.upper()
                            chunks = np.array_split(np.arange(len(t)), min(100, max(1,len(t)//30)))
                            cx = [t[g].mean() for g in chunks]
                            if prod:
                                ax.fill_between(cx, [y[g].min() for g in chunks],
                                                [y[g].max() for g in chunks],color=col,alpha=.12,lw=0)
                            else:
                                ax.plot(t,y,lw=.5,color=col,alpha=.27,rasterized=True)
                            ax.plot(cx, [y[g].mean() for g in chunks], lw=1.3,color=col,label=tag,
                                    ls="--" if key=="groups" and h else "-")
                for ax,(key,_,_) in zip(axes.ravel(),terms):
                    if ax.lines:
                        if not prod or key=="groups":
                            ax.legend(frameon=True, framealpha=.86, edgecolor="none", fontsize=7.8,
                                      loc="upper right",ncol=2)
                    else:
                        ax.text(.5,.5,"No pressure-coupled data",transform=ax.transAxes,ha="center")
                    ax.set_xlabel("Production time (ns)" if prod else "Equilibration time (ps)", fontsize=9)
                emit(fig, ("Production   ·   bin minima, maxima and means" if prod
                           else "Equilibration   ·   raw traces and bin means"),
                     "production" if prod else "equilibration")


def index(out, report):
    esc = lambda v: html.escape(str(v))
    flag = "合成测试数据，不能作为真实模拟结果。" if report["synthetic"] else "基于 GROMACS 阶段文件及验收回执。"
    page = ['<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>3ABV 模拟质量</title>',
            '<style>body{margin:4% auto;max-width:1040px;font:16px/1.6 sans-serif;color:#243849}'
            'td,th{border-bottom:1px solid #ccc;text-align:left;padding:6px 12px}img{width:100%}'
            'strong{color:#874112}table{border-collapse:collapse}</style><body>',
            '<h1>3ABV 模拟质量审核</h1><strong>'+flag+' '+esc(report["status"])+'</strong>',
            '<p><a href="quality.pdf">图表 PDF</a> · <a href="summary.csv">阶段状态</a> · '
            '<a href="assessment.json">完整审核数据</a></p>',
            '<p>温压、密度与体积取各阶段后半段，比较五个近似等长块的首末均值。图中深线为分箱均值，生产阶段色带表示每箱的最小值与最大值。'
            '单点波动不直接视为失衡。性能区间按实际记录计算，缺失时不插值。</p>']
    for name, stages in report["members"].items():
        page += ['<h2>'+esc(name)+'</h2><table><tr><th>阶段</th><th>结论</th><th>观测量</th><th>备注</th></tr>']
        for k,q in stages.items():
            detail = ""
            if "final_atom" in q:
                detail = f"最大力 {q['max_force']:.3f} / {q['force_limit']}，{q['final_atom']['site']}"
            elif "diagnostics" in q:
                diag = q["diagnostics"]
                detail = f"{diag['Temperature']['mean']:.2f} K，{diag['Pressure']['mean']:.2f} bar"
                if "Density" in diag:
                    detail += f"，{diag['Density']['mean']:.2f} kg/m³"
            note = "，".join(q["issues"]+q["notes"])
            page.append("<tr>"+"".join("<td>"+esc(v)+"</td>" for v in (k.upper(),q["status"],detail,note))+"</tr>")
        page.append("</table>")
        for p in sorted((out/name).glob("*.png")):
            page.append('<img alt="'+esc(p.stem)+'" src="'+esc(name+"/"+p.name)+'">')
    save(out/"index.html","\n".join(page+["</body></html>"]))


def build(root, out, gmx=None, preview=False):
    root, out = Path(root).resolve(), Path(out).resolve()
    require(not out.exists() and root not in out.parents and out != root, "Use a new report folder outside live-md")
    if gmx:
        executable = shutil.which(str(gmx))
        require(executable, "GROMACS executable not found")
        gmx = Path(executable).resolve()
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=str(out.parent), prefix="quality_") as td:
        d = Path(td)/"report"
        d.mkdir()
        report = collect(root, d, gmx, preview)
        plot(d, report)
        index(d, report)
        report["files"] = {p.relative_to(d).as_posix(): run.digest(p) for p in sorted(d.rglob("*")) if p.is_file()}
        save(d/"assessment.json",report)
        save(d/"assessment.sha256",sha(d/"assessment.json"))
        for attempt in range(10):
            try:
                require(not out.exists(), "Concurrent report destination")
                d.rename(out)
                break
            except PermissionError as exc:
                if getattr(exc, "winerror", None) not in (5, 32, 33) or attempt == 9:
                    raise
                time.sleep(.05*(attempt+1))
    return report


def verify(out):
    out = Path(out).resolve()
    require(sha(out/"assessment.json")==(out/"assessment.sha256").read_text().strip(), "Changed quality summary")
    doc = read(out/"assessment.json")
    require(doc["schema"]==SCHEMA, "Wrong quality schema")
    for k,h in doc["files"].items():
        path = (out/k).resolve()
        require(out in path.parents and run.digest(path)==h, "Changed quality artifact "+k)
    return doc


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--gmx")
    parser.add_argument("--preview", action="store_true")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if args.verify:
        doc = verify(args.out)
    else:
        if not args.root:
            parser.error("--root is required for report generation")
        doc = build(args.root, args.out, args.gmx, args.preview)
    print(doc["status"], args.out/"index.html")
    raise SystemExit(0 if doc["status"] in ("PASS","TEST_OK","REVIEW") else 2)

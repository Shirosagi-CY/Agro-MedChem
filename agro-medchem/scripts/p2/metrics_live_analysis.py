"""Time-series, RMSF and matched SASA analysis of continuous 3ABV BCD / Pyd trajectories."""
import argparse
import hashlib
import math
import tempfile
from itertools import islice
from pathlib import Path

import numpy as np

import contacts_live_analysis as core
import analyze282 as base
import motion282 as mo
import surface282 as surface
from mw import read, require, save, sha, table
from poses import csvrows


SCHEMA = "3abv-metrics-v1"
TIME = core.it.TIME
SASA = (*surface.BASE, "ligand_buried_nm2", "ligand_buried_pct", "two_sided_nm2")
TEAL, RUST, INK, BLUE = "#00776b", "#b55225", "#2a425a", "#506fb2"


def check_sasa(sasa, samples, name, stride_ps):
    """Keep SASA on its actual grid. Reject gaps and inconsistent derived quantities."""
    ticks = [r for r in samples if abs(r["relative_ps"]-round(r["relative_ps"]/stride_ps)*stride_ps) < 1.e-7]
    values = list(sasa)
    require(len(values) == len(ticks) and values, "Incomplete or empty SASA grid")
    rows = []
    for source, ix in zip(values, ticks):
        require(source.get("member", name) == name and
                abs(float(source["relative_ps"])-ix["relative_ps"]) < 1.e-7 and
                all(float(source[k]) == ix[k] for k in ("row", "part", "step") if k in source),
                "Wrong SASA member, order or time")
        derived = surface.derive([float(source[k]) for k in surface.BASE])
        require(all(math.isclose(float(source[k]), v, rel_tol=1.e-9, abs_tol=1.e-8)
                    for k, v in derived.items()), "SASA derived values disagree with component areas")
        rows.append(dict({k: ix[k] for k in TIME}, **derived))
    return rows


def numeric(rows, k):
    return np.array([float(v[k]) for v in rows], dtype=float)


def summaries(rows):
    return {k: base.stats(numeric(rows, k)) for k in rows[0] if k not in TIME}


def block_means(rows, start, end, width):
    """Left-closed intervals with the shared final endpoint assigned to the last block."""
    t = numeric(rows, "relative_ps")
    n = max(1, math.ceil((end-start)/width))
    blocks = np.minimum(np.floor((t-start)/width).astype(int), n-1)
    require((blocks >= 0).all() and (t <= end+1.e-7).all(), "Block outside sampled window")
    cols = [k for k in rows[0] if k not in TIME]
    values = np.array([[float(v[k]) for k in cols] for v in rows])
    result = []
    for k in np.unique(blocks):
        selected = blocks == k
        times = t[selected]
        result.append(dict(block=int(k+1), start_ps=float(times[0]), last_ps=float(times[-1]),
                           relative_ps=float(times.mean()), valid=len(times),
                           **dict(zip(cols, values[selected].mean(axis=0)))))
    require(sum(v["valid"] for v in result) == len(rows), "Missing samples in block means")
    return result


def record(c, frames, sasa, d, st, preview, mass_rmsd, extra):
    refs = core.check_context(c, preview)
    require(len(c.stored) == 0, "Expected unfit frames and c.stored=()")
    metric = mo.Metrics(c, extra, mass_rmsd, st["DA_A"], st["DHA_deg"])
    ref = "production_start" if np.array_equal(c.ref, c.target) else "supplied_reference"
    selections = {}
    for k, (align, group) in metric.pairs.items():
        fit = mo.FIT[align]
        selections[k] = dict(fit=align, fit_group=fit, fit_count=len(c.groups[fit]),
                             measure_group=group, measure_count=len(c.groups[group]),
                             fit_weight="mass" if c.weight is not None else "equal",
                             rmsd_weight="mass" if mass_rmsd else "equal",
                             reference="original_docking" if align == "docking" else ref)
    save(d/"selections.json", selections)
    table(d/"selections.csv", [dict(metric=k, **v) for k, v in selections.items()])
    table(d/"solute.csv", c.rows)
    table(d/"atoms.csv", c.lig)
    samples = []
    digest = hashlib.sha256()
    for ix, raw in frames:
        stamp = core.stamp(ix, samples, st)
        xyz = np.asarray(raw, dtype="<f8", order="C")
        try:
            samples.append(metric.add(stamp, xyz, ()))
        except Exception as exc:
            raise ValueError(f"{c.name} step {stamp['step']}: {exc}") from exc
        digest.update(xyz)
        if len(samples) % 5000 == 0:
            print(c.name, len(samples), "motion frames", flush=True)
    count = len(samples)
    require(count >= 2, "RMSF needs at least two valid samples")
    areas = check_sasa(sasa, samples, c.name, st["sasa_ps"])
    first, last = (float(v["relative_ps"]) for v in (samples[0], samples[-1]))
    start = math.floor(first/st["block_ps"])*st["block_ps"]
    blocks = block_means(samples, start, last, st["block_ps"])
    surface_blocks = block_means(areas, start, last, st["block_ps"])
    for filename, rows in (("timeseries", samples), ("sasa", areas), ("blocks", blocks),
                           ("sasa-blocks", surface_blocks), ("methods", base.compare(c.name, samples))):
        table(d/(filename+".csv"), rows)
    motion_stats = summaries(samples)
    surface_stats = summaries(areas)
    table(d/"summary.csv", [dict(source=k, metric=name, **stats)
          for k, group in (("motion", motion_stats), ("sasa", surface_stats)) for name, stats in group.items()])
    runs = base.events(samples, st["pose_A"], st["hold_ps"])
    base.table_allow_empty(d/"motion-events.csv", runs,
                           "start_ps end_ps span_ps count maximum_A largest_gap_A max_COM_A")
    fluctuations = metric.details()
    for r in fluctuations:
        if r["member_row"] != "":
            r["member_row"] = str(r["member_row"])
    table(d/"rmsf.csv", fluctuations)
    ca = base.quick_views(d, fluctuations)
    sites, pairs = metric.hb.occupancy(count)
    table(d/"residue-occupancy.csv", sites)
    base.table_allow_empty(d/"hbonds.csv", pairs,
                           "site residue donor donor_row acceptor acceptor_row frames valid occupancy_pct")
    base.table_allow_empty(d/"hbond-events.csv", metric.hb.events,
                           "step relative_ps site residue donor hydrogen acceptor donor_row H_row "
                           "acceptor_row member_row R_reference DA_A DHA_deg")
    by_chain = {}
    for tag in ("B", "C", "D", "all", "pocket"):
        group = [v for v in ca if tag == v["chain"] or tag == "all" or
                 (tag == "pocket" and v["in_pocket"])]
        by_chain[tag] = dict(residues=len(group), global_mean_A=float(numeric(group, "RMSF_A").mean()),
                             local_mean_A=None if tag == "all" else float(numeric(
                                 group, "pocket_fit_A" if tag == "pocket" else "chain_local_A").mean()))
    return dict(schema=SCHEMA, member=c.name, preview=preview, settings=st, count=count,
                task=c.status.get("task"), pose_id=c.status.get("pose_id"), sasacount=len(areas),
                first_ps=first, last_ps=last, first_step=samples[0]["step"], last_step=samples[-1]["step"],
                parts=sorted({v["part"] for v in samples}), blocks=len(blocks),
                sasa_blocks=len(surface_blocks), identity_checks=count, C13=c.name[0],
                R_reference_H28_H29=refs, reference=ref, solute_A_sha256=digest.hexdigest(),
                target_A_sha256=hashlib.sha256(np.ascontiguousarray(c.target, dtype="<f8")).hexdigest(),
                docking_A_sha256=hashlib.sha256(np.ascontiguousarray(c.dock, dtype="<f8")).hexdigest(),
                selections=selections, pocket=list(c.status["pocket"]), ca_rmsf=by_chain,
                summary=motion_stats, sasa=surface_stats, pose_excursions=len(runs),
                triplets=len(metric.hb.events))


def analyze(c, frames, out, *, sasa, preview=False, interval_ps=10., sasa_ps=100., block_ps=1000.,
            da_A=3.5, dha_deg=150., pose_A=2., hold_ps=200., mass_rmsd=False, extra=(), plot=True):
    """Use an ordered (ix, xyz_A) stream and sparse surface282.derive records with relative_ps."""
    require(0 < interval_ps <= sasa_ps <= block_ps < math.inf and
            all(abs(t/interval_ps-round(t/interval_ps)) < 1.e-7 for t in (sasa_ps, block_ps)) and
            2 <= da_A <= 5 and 90 <= dha_deg <= 180 and 0 < pose_A < math.inf and
            0 <= hold_ps < math.inf, "Invalid clock or geometry thresholds")
    dt = getattr(c, "clock", {}).get("dt_ps")
    stride = round(interval_ps/dt) if dt else None
    require(not dt or abs(stride*dt-interval_ps) < 1.e-7, "Unexpected simulation step interval")
    st = dict(stride=stride, interval_ps=float(interval_ps), sasa_ps=float(sasa_ps),
              block_ps=float(block_ps), DA_A=float(da_A), DHA_deg=float(dha_deg),
              pose_A=float(pose_A), hold_ps=float(hold_ps))
    out = Path(out)
    core.it.p.fresh(out)
    with tempfile.TemporaryDirectory(dir=str(out.parent), prefix="metrics_") as tmp:
        d = Path(tmp)/"out"
        d.mkdir()
        q = record(c, frames, sasa, d, st, preview, mass_rmsd, extra)
        if plot:
            plot_member(d, q)
        core.seal(d, q)
        core.it.p.commit(d, out)
    return q


def verify(out):
    d = Path(out)
    require(sha(d/"result.json") == (d/"result.sha256").read_text().strip(), "Changed metrics result")
    q = read(d/"result.json")
    require(q["schema"] == SCHEMA and q["count"] == q["identity_checks"], "Invalid motion manifest")
    for k, h in q["files"].items():
        require(Path(k).name == k and sha(d/k) == h, "Changed motion file " + k)
    samples = csvrows(d/"timeseries.csv")
    st = q["settings"]
    clock = []
    for r in samples:
        t = {k: (float(r[k]) if k == "relative_ps" else int(r[k])) for k in TIME}
        clock.append(core.stamp(t, clock, st))
    require(len(clock) == q["count"] and clock[0]["relative_ps"] == q["first_ps"] and
            clock[-1]["relative_ps"] == q["last_ps"], "Changed motion grid")
    areas = check_sasa(csvrows(d/"sasa.csv"), clock, q["member"], st["sasa_ps"])
    require(len(areas) == q["sasacount"], "Wrong surface sampling")
    start = math.floor(q["first_ps"]/st["block_ps"])*st["block_ps"]
    for group, rows, f in (("summary", samples, "blocks.csv"), ("sasa", areas, "sasa-blocks.csv")):
        expected = summaries(rows)
        require(all(math.isclose(v, q[group][k][s], abs_tol=1.e-10, rel_tol=1.e-10)
                    for k, row in expected.items() for s, v in row.items()), "Changed motion statistics")
        old = csvrows(d/f)
        rebuild = block_means(rows, start, q["last_ps"], st["block_ps"])
        require(len(old) == len(rebuild) and
                all(math.isclose(float(a[k]), v, abs_tol=1.e-10, rel_tol=1.e-10)
                    for a, b in zip(old, rebuild) for k, v in b.items()), "Wrong block means")
    active = {t["step"]: set() for t in clock}
    events = csvrows(d/"hbond-events.csv")
    for event in events:
        require(float(event["DA_A"]) <= st["DA_A"] and float(event["DHA_deg"]) >= st["DHA_deg"],
                "Invalid hydrogen-bond geometry")
        active[int(event["step"])].add((event["donor_row"], event["acceptor_row"]))
    require(len(events) == q["triplets"] and all(len(active[int(v["step"])]) == int(v["nHbond"])
            for v in samples), "Inconsistent H-bond event count")
    require(len(csvrows(d/"residues.csv")) == 479 and len(csvrows(d/"ligand.csv")) == 42,
            "Incomplete RMSF tables")
    return q



def style(ax, heading, ylabel, xlabel="Production-relative time (ns)"):
    ax.set_title(heading, loc="left", fontsize=10.5, color=INK, pad=7, fontweight="bold")
    ax.set_xlabel(xlabel, fontsize=9)
    ax.set_ylabel(ylabel, fontsize=9)
    from publication_axes import numeric_y
    numeric_y(ax)
    ax.set_axisbelow(True)
    ax.tick_params(labelsize=8.5)
    ax.margins(x=.015)
    ax.ticklabel_format(style="plain", useOffset=False, axis="y")
    series_values = [line.get_ydata() for line in ax.lines]
    if series_values:
        values = np.concatenate(series_values)
        if np.ptp(values) < 1.e-6 and ylabel != "Unique D–A pairs":
            # Synthetic rigid structures can have roundoff-only changes in Rg / RMSD.
            center = float(values.mean())
            dy = max(.02, .01*abs(center))
            if abs(center) < 1.e-6:
                ax.set_ylim(-.001, dy)
                ax.text(.5, .55, "All values below 0.000001", transform=ax.transAxes,
                        ha="center", va="center", fontsize=9, color=INK)
            else:
                ax.set_ylim(center-dy, center+dy)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)


def read_series(d):
    samples = {}
    for kind, raw, block in (("motion", "timeseries.csv", "blocks.csv"),
                             ("sasa", "sasa.csv", "sasa-blocks.csv")):
        for key, suffix in ((raw, ""), (block, "_mean")):
            rows = csvrows(d/key)
            samples[kind+suffix] = {k: numeric(rows, k) for k in rows[0]}
    return samples


def series(ax, data, key, label, color):
    kind = "sasa" if key in SASA else "motion"
    raw, smooth = data[kind], data[kind+"_mean"]
    if key.startswith("nHbond"):
        from matplotlib.ticker import MultipleLocator
        hue = "#C16150" if color == TEAL else "#51ADB2"
        ax.plot(raw["relative_ps"]/1000.,raw[key],lw=1,alpha=.74,color=hue,label=label,rasterized=True,
                zorder=3 if color == TEAL else 2)
        ax.yaxis.set_major_locator(MultipleLocator(1))
        ax.set_ylim(0, max(3, int(max(float(raw[key].max()), ax.get_ylim()[1]-1))+1))
        return
    ax.plot(raw["relative_ps"]/1000., raw[key], lw=.55, alpha=.36, color=color,
            rasterized=True, marker="." if len(raw[key]) == 1 else None)
    ax.plot(smooth["relative_ps"]/1000., smooth[key], lw=1.5, label=label, color=color,
            ls="--" if color == RUST else "-",
            marker="o" if len(smooth[key]) <= 10 else None, ms=3.8)


def panel(ax, data, spec):
    heading, ylabel, curves = spec
    for (key, label), color in zip(curves, (TEAL, RUST, BLUE)):
        series(ax, data, key, label, color)
    style(ax, heading, ylabel)
    if len(curves) > 1:
        ax.legend(frameon=False, fontsize=8, ncol=len(curves),
                  loc="upper right" if curves[0][0].startswith("nHbond") else "best")


def line_figure(q, groups):
    plt = core.pyplot()
    fig, axes = plt.subplots(len(groups)//2, 2, figsize=(12., len(groups)*1.35+.65),
                             constrained_layout=True, squeeze=False)
    block = q["settings"]["block_ps"]/1000.
    fig.suptitle(core.title(q)+f"    |    raw traces and {block:g} ns block means",
                 color=INK, fontsize=12.7, fontweight="bold")
    return plt, fig, axes.ravel()


def rmsf_plot(dest, q, members):
    plt = core.pyplot()
    fig, axes = plt.subplots(4, 1, figsize=(11.5, 9.8), constrained_layout=True)
    paired = len(members) == 2
    headline = core.title(q)
    if paired:
        headline = headline.replace("R-Pyd", "R-Pyd vs S-Pyd")+" each"
    fig.suptitle(headline+"   |   RMSF", fontsize=13, fontweight="bold", color=INK)
    for ix, (label, d) in enumerate(members):
        ca = csvrows(d/"residues.csv")
        for ax, key in zip(axes, "BCD"):
            selected = [r for r in ca if r["chain"] == key]
            ids = numeric(selected, "resid")
            # Break at unresolved residue gaps rather than joining across them.
            breaks = np.flatnonzero(np.diff(ids) > 1)+1
            x = np.insert(ids, breaks, np.nan)
            a = np.insert(numeric(selected, "RMSF_A"), breaks, np.nan)
            ax.plot(x, a, color=(TEAL, RUST)[ix], lw=1.2, ls=("-", "--")[ix],
                    label=label if paired else "Protein fit")
            if not paired:
                ax.plot(x, np.insert(numeric(selected, "chain_local_A"), breaks, np.nan),
                        color=RUST, lw=1.05, label="Chain fit")
            if ix == 0:
                style(ax, "Chain "+key+"   ·   Cα after protein backbone fit" if paired
                      else "Chain "+key+"   ·   Cα", "RMSF (Å)", "Original residue number")
        ligand = sorted(csvrows(d/"ligand.csv"), key=lambda r: int(r["reference_row"]))
        ref_ids = numeric(ligand, "reference_row")
        require(np.array_equal(ref_ids, np.arange(1,43)), "Incomplete ligand reference mapping")
        axes[3].plot(ref_ids, numeric(ligand, "pocket_fit_A"), color=(TEAL, RUST)[ix],
                     marker="o", ms=2.8, lw=1.15, label=label if paired else "Pocket fit")
        if not paired:
            axes[3].plot(ref_ids, numeric(ligand, "ligand_fit_A"), color=RUST, marker="o",
                         ms=2.8, lw=1.15, label="Ligand fit")
    axes[3].set_xticks([1, 5, 10, 13, 16, 20, 25, 28, 29, 35, 40, 42])
    style(axes[3], "Ligand atoms   ·   pocket fit" if paired else "Ligand atoms",
          "RMSF (Å)", "R reference atom number")
    for ax in axes:
        ax.legend(ncol=2, loc="best", frameon=False, fontsize=8)
        ax.set_ylim(bottom=0.)
    core.figure_files(plt, fig, dest)


def plot_member(d, q):
    data = read_series(d)
    groups = [
        ("Backbone and internal motion", "RMSD (Å)",
         [("protein_A", "Backbone"), ("ligand_internal_A", "Ligand self-fit")]),
        ("Ligand pose", "RMSD (Å)",
         [("ligand_pose_A", "Pocket fit"), ("ligand_global_A", "Protein fit"),
          ("ligand_dock_A", "Docking reference")]),
        ("Binding pocket backbone", "RMSD (Å)",
         [("pocket_global_A", "Protein fit"), ("pocket_local_A", "Pocket fit")]),
        ("Ligand displacement", "Distance (Å)",
         [("ligand_COM_A", "Centre of mass"), ("pocket_nearest_A", "Nearest pocket contact")]),
        ("Direct H bonds", "Unique D–A pairs",
         [("nHbond", "Whole protein"), ("nHbond_pocket", "Fixed pocket")]),
        ("Target residues", "Nearest heavy atoms (Å)",
         [("B173_nearest_A", "B173"), ("D91_nearest_A", "D91"), ("C46_nearest_A", "C46")]),
    ]
    shape = [
        ("Protein compactness", "Rg (Å)", [("Rg_Protein_A", "Protein"), ("Rg_Protein_LIG_A", "Complex")]),
        ("Ligand compactness", "Rg (Å)", [("Rg_LIG_A", "Ligand")]),
        ("Subunit motion after local fit", "RMSD (Å)", [("chain_"+k+"_local_A", k) for k in "BCD"]),
        ("Subunit compactness", "Rg (Å)", [("Rg_Chain_"+k+"_A", k) for k in "BCD"]),
        ("Exposed surface area", "SASA (nm²)",
         [("complex_nm2", "Complex"), ("protein_alone_nm2", "Isolated protein")]),
        ("Ligand surface area", "SASA (nm²)",
         [("ligand_alone_nm2", "Isolated ligand"), ("ligand_bound_nm2", "Bound ligand")]),
        ("Pocket surface in complex", "SASA (nm²)", [("pocket_bound_nm2", "Pocket")]),
        ("Ligand surface buried", "Fraction (%)", [("ligand_buried_pct", "Buried")]),
    ]
    for name, panels in (("motion", groups), ("shape-sasa", shape)):
        plt, fig, axes = line_figure(q, panels)
        for ax, spec in zip(axes, panels):
            panel(ax, data, spec)
        core.figure_files(plt, fig, d/name)
    rmsf_plot(d/"rmsf", q, [(q["member"], d)])


def alignment(dirs, file, key, metrics):
    def indexed(path):
        src = csvrows(path/file)
        by_id = {key(r): r for r in src}
        require(len(src) == len(by_id), "Duplicate RMSF identity")
        return by_id
    a, b = map(indexed, dirs)
    require(a.keys() == b.keys(), "Different RMSF memberships")
    result = []
    for k, v in a.items():
        w = b[k]
        require(v["element"] == w["element"] and v["residue"] == w["residue"], "Wrong RMSF alignment")
        row = dict(identity=k, R_atom=v["atom"], S_atom=w["atom"], R_system_row=v["system_row"],
                   S_system_row=w["system_row"], R_member=v["member_row"], S_member=w["member_row"])
        for m in metrics:
            r, s = float(v[m]), float(w[m])
            row.update({"R_"+m:r, "S_"+m:s, "S_minus_R_"+m:s-r})
        result.append(row)
    return result


def compare(r_out, s_out, comparison_out, *, plot=True):
    paths = [Path(r_out), Path(s_out)]
    a, b = map(verify, paths)
    require(a["member"] == "R-Pyd" and b["member"] == "S-Pyd" and all(
            a[k] == b[k] for k in ("count", "first_ps", "last_ps", "preview", "settings",
                                   "reference", "sasacount")), "Unmatched time grids or modes")
    for k in a["selections"]:
        require(all(a["selections"][k][f] == b["selections"][k][f] for f in
                    ("fit_group", "measure_group", "fit_weight", "rmsd_weight", "reference")),
                "Different RMSD definitions")
    matched_pocket = set(a["pocket"]) == set(b["pocket"])
    data = [read_series(path) for path in paths]
    require(all(np.array_equal(data[0][k]["relative_ps"], data[1][k]["relative_ps"])
                for k in data[0]), "Mismatched motion or SASA samples")
    out = Path(comparison_out)
    core.it.p.fresh(out, *paths)
    with tempfile.TemporaryDirectory(dir=str(out.parent), prefix="motion_compare_") as tmp:
        d = Path(tmp)/"out"
        d.mkdir()
        rows, block = [], []
        for group, name in (("summary", "motion"), ("sasa", "sasa")):
            r, s = [t[name+"_mean"] for t in data]
            for key in a[group]:
                x, y = a[group][key], b[group][key]
                rows.append(dict(source=name, metric=key, count=x["count"], R_mean=x["mean"],
                                 S_mean=y["mean"], S_minus_R=y["mean"]-x["mean"],
                                 R_sd=x["sd"], S_sd=y["sd"], R_last=x["last"], S_last=y["last"]))
                for i, t in enumerate(r["relative_ps"]):
                    block.append(dict(source=name, metric=key, block=i+1, relative_ps=t, valid=int(r["valid"][i]),
                                      R_mean=r[key][i], S_mean=s[key][i], S_minus_R=s[key][i]-r[key][i]))
        table(d/"comparison.csv", rows)
        table(d/"comparison-blocks.csv", block)
        table(d/"comparison-residues.csv", alignment(paths, "residues.csv", mo.site,
                                                    ("RMSF_A", "chain_local_A")))
        table(d/"comparison-ligand.csv", alignment(paths, "ligand.csv", lambda r: r["reference_row"],
                                                  ("protein_fit_A", "pocket_fit_A", "ligand_fit_A")))
        if plot:
            panels = [("protein_A", "Protein backbone", "RMSD (Å)"),
                      ("ligand_pose_A", "Ligand pose after pocket fit", "RMSD (Å)"),
                      ("ligand_internal_A", "Ligand internal conformation", "RMSD (Å)"),
                      ("pocket_local_A", "Pocket backbone after pocket fit", "RMSD (Å)"),
                      ("Rg_Protein_A", "Protein compactness", "Rg (Å)"),
                      ("Rg_LIG_A", "Ligand compactness", "Rg (Å)"),
                      ("nHbond", "Direct H bonds", "Unique D–A pairs"),
                      ("ligand_buried_pct", "Ligand surface buried", "Fraction (%)")]
            plt, fig, axes = line_figure(a, panels)
            fig.suptitle(core.title(a).replace("R-Pyd", "R-Pyd vs S-Pyd")+
                         f" each    |    raw traces and {a['settings']['block_ps']/1000.:g} ns block means",
                         fontsize=12.3, color=INK, fontweight="bold")
            for ax, (key, label, unit) in zip(axes, panels):
                for source, tag, col in zip(data, ("R-Pyd", "S-Pyd"), (TEAL, RUST)):
                    series(ax, source, key, tag, col)
                style(ax, label, unit)
                ax.legend(frameon=False, fontsize=8, loc="upper right" if key=="nHbond" else "best", ncol=2)
            core.figure_files(plt, fig, d/"comparison")
            rmsf_plot(d/"comparison-rmsf", a, list(zip(("R-Pyd", "S-Pyd"), paths)))
        q = dict(schema=SCHEMA+"-comparison", preview=a["preview"], count=a["count"],
                 sasacount=a["sasacount"], matched_pocket=matched_pocket, R_pocket=a["pocket"],
                 S_pocket=b["pocket"], R_sha256=sha(paths[0]/"result.json"), S_sha256=sha(paths[1]/"result.json"))
        core.seal(d, q)
        core.it.p.commit(d, out)
    return q


def cli():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="stage", required=True)
    p = sub.add_parser("preview")
    p.add_argument("--source", required=True, type=Path)
    p.add_argument("--surface", required=True, type=Path)
    p.add_argument("--member", choices=["R-Pyd", "S-Pyd"], required=True)
    p.add_argument("--limit", type=int, default=500)
    p.add_argument("--out", required=True, type=Path)
    p = sub.add_parser("verify")
    p.add_argument("--out", required=True, type=Path)
    p = sub.add_parser("compare")
    p.add_argument("--r", required=True, type=Path)
    p.add_argument("--s", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    a = parser.parse_args()
    if a.stage == "preview":
        m = read(a.source/"manifest.json")
        require(m["synthetic_only"] and m["schema"] == base.p.SCHEMA, "Expected P2.8.1 preview")
        c = mo.setup(a.source/a.member, m, a.member)
        c.stored = ()
        frames = ((ix, x) for ix, x, _, _ in base.p.decoded(a.source, m, a.member))
        sasa = [r for r in csvrows(a.surface/a.member/"sasa.csv") if int(r["row"]) <= a.limit]
        q = analyze(c, islice(frames, a.limit), a.out, sasa=sasa, preview=True)
    elif a.stage == "verify":
        q = verify(a.out)
    else:
        q = compare(a.r, a.s, a.out)
    print(q["schema"], q["count"], "motion frames", q["sasacount"], "SASA samples", a.out)


if __name__ == "__main__":
    cli()

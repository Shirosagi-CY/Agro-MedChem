"""P2.8.3 for whole, continuous, unfit 3ABV BCD + Pyd production frames.
Import analyze(c, frames, out) with a motion282-compatible context. The standalone
preview command only accepts the project's synthetic P2.8.1 fixture.
"""
import argparse
import csv
import gzip
import hashlib
import math
import tempfile
from itertools import islice
from pathlib import Path

import numpy as np

import interact283 as it
import contacts283 as geom
import lifetime283 as life
import motion282 as mo
from mw import read, require, save, sha, table
from poses import csvrows


SCHEMA = "3abv-contact-analysis-v1"
TARGETS = ("B:173", "D:91")
PAIR_FIELDS = ("kind site residue protein ligand hydrogen protein_rows ligand_rows H_row member_rows "
               "R_reference_rows hits valid occupancy_pct min_A mean_A max_A mean_angle_deg mean_axis_deg")
HISTORY = ("HB", "HP", "PF", "PT", "XB", "PI", "ANY")
LABELS = ("H-bond", "Nonpolar", "Face", "Edge", "Halogen", "All π", "Any")


def check_context(c, preview):
    require(c.name in ("R-Pyd", "S-Pyd") and len(c.rows) == mo.N and len(c.lig) == 42,
            "Expected 3ABV BCD and the ordered 42-atom Pyd ligand")
    require(preview or not (c.status.get("synthetic_analysis") or
            c.status.get("charge_source") == "ZERO_PLACEHOLDER" or
            any(r.get("mode") == "preview" or r.get("charge_source") == "ZERO_PLACEHOLDER"
                for r in c.lig)), "Synthetic or placeholder-charge context requires preview=True")
    require(c.identity["cip"] == {"13": c.name[0]} and len(c.h) == len(c.par) == 3812,
            "C13 or hydrogen count mismatch")
    require(all(int(r["system_row"]) == i for i, r in enumerate(c.rows, 1)),
            "Non-contiguous solute mapping")
    for h, parent in zip(c.h, c.par):
        require(c.rows[h]["element"] == "H" and int(c.rows[h]["parent_system"]) == parent+1 and
                c.adj[h] == {parent} and c.rows[parent]["element"] != "H", "Hydrogen-parent mismatch")
    for i, r in enumerate(c.lig, 1):
        s = c.rows[mo.P+i-1]
        require(int(r["member_row"]) == int(s["local_row"]) == i and
                int(r["reference_row"]) == int(s["reference_row"]) and
                r["atom"] == s["atom"] and r["element"] == s["element"] and
                (r["element"] != "H" or int(r["parent_row"]) + mo.P == int(s["parent_system"])),
                "Invalid member/solute row " + str(i))
    refs = [int(c.lig[i]["reference_row"]) for i in (27, 28)]
    require(refs == ([28, 29] if c.name == "R-Pyd" else [29, 28]) and
            all(int(c.lig[i]["parent_row"]) == 9 for i in (27, 28)) and
            sorted(int(r["reference_row"]) for r in c.lig) == list(range(1, 43)),
            "Broken H28/H29 or reference map")
    return refs


def stamp(ix, clock, st):
    t = {"relative_ps": float(ix["relative_ps"])}
    for k in ("row", "step", "part"):
        t[k] = int(ix[k])
        require(t[k] == ix[k] and t[k] >= 0, "Nonintegral or negative frame ID")
    require(math.isfinite(t["relative_ps"]) and t["relative_ps"] >= 0, "Bad relative time")
    if clock:
        prev = clock[-1]
        delta = t["step"] - prev["step"]
        if st["stride"] is None:
            st["stride"] = delta
        require(delta > 0 and delta == st["stride"] and t["row"] == prev["row"]+1 and
                t["part"] >= prev["part"] and
                abs(t["relative_ps"] - prev["relative_ps"] - st["interval_ps"]) < 1.e-7,
                "Repeated, missing, reversed or discontinuous frame")
    return {k: t[k] for k in it.TIME}


def process(c, frames, d, st, preview, sites, pairs):
    refs = check_context(c, preview)
    table(d/"solute.csv", c.rows)
    table(d/"atoms.csv", c.lig)
    geo = geom.Geometry(c, st["geometry"], sites, pairs)
    cat = geo.catalog
    require(cat["names"]["B:173"] == "TRP" and cat["names"]["D:91"] == "TYR",
            "B173 or D91 lost its original residue identity")
    save(d/"features.json", cat)
    hydrogen = mo.Hydrogen(c, st["DA_A"], st["DHA_deg"])
    donors = {}
    for k in TARGETS:
        i = geo.protein[k][geom.DONORS[k]]
        hs = sorted(j for j in c.adj[i] if c.rows[j]["element"] == "H")
        require(len(hs) == 1, "Verify side-chain donor protonation on " + k)
        donors[k] = (i, hs[0], geo.lig["O16"])
    pair_stats = it.Pairs()
    clock, masks, distances, events, trace = [], [], [], [], []
    digest = hashlib.sha256()
    with gzip.open(d/"contacts.csv.gz", "xt", encoding="ascii", compresslevel=3, newline="") as fp, \
            gzip.open(d/"distances.csv.gz", "xt", encoding="ascii", compresslevel=3, newline="") as df:
        contacts = csv.writer(fp)
        contacts.writerow(geom.FIELDS)
        dw = csv.writer(df)
        dw.writerow(it.TIME + [k+s for k in geo.selections for s in ("_A", "_protein_row", "_ligand_row")])
        for index, (ix, raw) in enumerate(frames):
            t = stamp(ix, clock, st)
            x = np.asarray(raw, dtype="<f8", order="C")
            require(x.shape == (mo.N, 3) and np.isfinite(x).all(), "Invalid solute coordinates")
            digest.update(x)
            try:
                c.tracker.validate(x)
                h = hydrogen.observe(x, t)
                mask, found, detail = geo.observe(x, t, hydrogen.events)
            except Exception as exc:
                raise ValueError(f"{c.name} step {t['step']}: {exc}") from exc
            contacts.writerows(found)
            for f in found:
                pair_stats.update(f)
            dw.writerow(list(t.values()) + [v for item in detail for v in item])
            distances.append([a[0] for a in detail])
            trace.append(dict(t, **h, **{k+"_A": val[0] for k, val in zip(geo.selections, detail)
                                         if k.endswith("|donor-O16")}))
            for k, (i, j, a) in donors.items():
                trace[-1][k+"|H-O16_A"] = float(np.linalg.norm(x[j]-x[a]))
                trace[-1][k+"|DHA_deg"] = geom.angle(x[i]-x[j], x[a]-x[j])
                trace[-1][k+"|donor-O16_HB"] = int(any(
                    (r["donor_row"], r["H_row"], r["acceptor_row"]) == (i+1, j+1, a+1)
                    for r in hydrogen.events))
            for r in hydrogen.events:
                events.append((index, r["donor_row"], r["H_row"], r["acceptor_row"]))
            hydrogen.events.clear()
            clock.append(t)
            masks.append(mask)
            if len(clock) % 5000 == 0:
                print(c.name, len(clock), "contact frames", flush=True)
    count = len(clock)
    require(count >= 2, "Need at least two consecutive frames")
    st["lag_frames"] = min(count-1, st["lag_frames"])
    matrix = np.asarray(masks, np.uint8)
    np.savez_compressed(d/"fingerprints.npz", masks=matrix,
                        **{k: np.array([v[k] for v in clock]) for k in it.TIME})
    table(d/"timeseries.csv", trace)
    table(d/"distance-summary.csv", [dict(measure=k, **it.a.stats(v))
                                     for k, v in zip(geo.selections, np.asarray(distances).T)])
    occupancy = it.residue_table(cat, matrix, c.status["pocket"])
    table(d/"occupancy.csv", occupancy)
    it.save_gz(d/"blocks.csv.gz", ["block", "site", "start_ps", "last_ps", "valid", *geom.MASKS],
               it.blocks(cat, matrix, clock, st["block_frames"]))
    it.a.table_allow_empty(d/"pairs.csv", list(pair_stats.summary(c.rows, count)), PAIR_FIELDS)
    values = life.analyze(events, clock, c.rows, st["interval_ps"], st["gap_frames"], st["lag_frames"])
    for key, items, header in zip(("lifetimes", "episodes", "survival"), values, it.HEADERS):
        it.a.table_allow_empty(d/(key+".csv"), items, header)
    stats = {}
    for kind, signal in it.signals(matrix).items():
        n = int(signal.any(axis=1).sum())
        stats[kind] = dict(unique_residues=int(signal.any(axis=0).sum()), frames=n,
                           any_pct=100*n/count, mean_residues=float(signal.sum()/count))
    target = {v["site"]: v for v in occupancy if v["site"] in TARGETS}
    simultaneous = int(np.all((matrix[:, [geo.lookup[k] for k in TARGETS]] & geom.BITS["HB"]) != 0,
                              axis=1).sum())
    return dict(schema=SCHEMA, member=c.name, preview=preview, task=c.status.get("task"),
                pose_id=c.status.get("pose_id"), settings=st, bits=geom.BITS,
                solute_A_sha256=digest.hexdigest(), count=count, first=clock[0], last=clock[-1],
                parts=sorted({t["part"] for t in clock}), cip=c.identity["cip"],
                reference_H28_H29=refs, hydrogen_parents=len(c.h), identity_checks=count,
                pocket=list(c.status["pocket"]), records=pair_stats.n, triplets=len(events),
                distinct_pairs=len(pair_stats.byid), types=stats, targets=target,
                both_targets_HB_frames=simultaneous, both_targets_HB_pct=100*simultaneous/count,
                donor_H_O16_system_rows={k: [int(i+1) for i in v] for k, v in donors.items()},
                donor_O16_HB_pct={k: 100*sum(v[k+"|donor-O16_HB"] for v in trace)/count
                                  for k in donors},
                mean_nHbond=float(np.mean([v["nHbond"] for v in trace])))


def seal(folder, q):
    q["files"] = {p.name: sha(p) for p in sorted(folder.iterdir()) if p.is_file()}
    save(folder/"result.json", q)
    save(folder/"result.sha256", sha(folder/"result.json"))
    return q


def verify(out):
    """Rebuild the residue masks and all lifetime tables from the recorded events."""
    d = Path(out)
    require(sha(d/"result.json") == (d/"result.sha256").read_text().strip(), "Changed contact result")
    q = read(d/"result.json")
    require(q["schema"] == SCHEMA and q["bits"] == geom.BITS and q["count"] == q["identity_checks"],
            "Invalid contact analysis")
    for k, h in q["files"].items():
        require(Path(k).name == k and sha(d/k) == h, "Changed contact file " + k)
    cat = read(d/"features.json")
    st = q["settings"]
    geom.settings(st["geometry"])
    with np.load(d/"fingerprints.npz", allow_pickle=False) as archive:
        mask = archive["masks"]
        clock = [dict(zip(it.TIME, row)) for row in zip(*(archive[k].tolist() for k in it.TIME))]
    require(mask.shape == (q["count"], 479) and len(clock) == q["count"] and
            clock[0] == q["first"] and clock[-1] == q["last"], "Wrong sampling grid")
    checked = []
    for ix in clock:
        checked.append(stamp(ix, checked, st))
    calculated = it.residue_table(cat, mask, q["pocket"])
    reported = csvrows(d/"occupancy.csv")
    require(len(reported) == len(calculated) and
            all(all(str(v) == r[k] for k, v in p.items()) for p, r in zip(calculated, reported)),
            "Changed occupancy table")
    it.verify_distances(d, cat, clock)
    it.assert_event_consistency(d, cat, mask, clock, csvrows(d/"solute.csv"), st, q)
    return q


def analyze(c, frames, out, *, interval_ps=10., block_ps=1000., gap_frames=1, max_lag_ps=1000.,
            preview=False, da_A=3.5, dha_deg=150., sites=(), pairs=(), plot=True, step_stride=None):
    """Consume frames once. Each item contains a clock dict and an ordered (7590,3) Å array."""
    require(interval_ps > 0 and np.isfinite(interval_ps) and 0 <= max_lag_ps < math.inf and
            isinstance(gap_frames, int) and 0 <= gap_frames <= 100 and
            2 <= da_A <= 5 and 90 <= dha_deg <= 180, "Invalid frame or contact settings")
    size = round(block_ps / interval_ps)
    require(size >= 1 and abs(size*interval_ps - block_ps) < 1.e-7, "Invalid block duration")
    if step_stride is None and getattr(c, "clock", {}).get("dt_ps"):
        step_stride = round(interval_ps / c.clock["dt_ps"])
        require(abs(step_stride*c.clock["dt_ps"]-interval_ps) < 1.e-7, "Frame/step interval mismatch")
    st = dict(geometry=dict(geom.DEFAULTS), stride=step_stride, interval_ps=float(interval_ps),
              block_frames=size, gap_frames=gap_frames, lag_frames=int(max_lag_ps/interval_ps),
              DA_A=float(da_A), DHA_deg=float(dha_deg))
    out = Path(out)
    it.p.fresh(out)
    with tempfile.TemporaryDirectory(dir=str(out.parent), prefix="contacts_") as tmp:
        d = Path(tmp)/"out"
        d.mkdir()
        q = process(c, frames, d, st, preview, sites, pairs)
        if plot:
            plot_member(d, q)
        seal(d, q)
        it.p.commit(d, out)
    return q



def pyplot():
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    return plt


def figure_files(plt, fig, dest):
    for fmt in ("png", "pdf"):
        fig.savefig(str(dest)+"."+fmt, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def title(q):
    return ("Synthetic test   |   " if q["preview"] else "Production   |   ") + \
           "3ABV BCD   |   " + q["member"] + "   |   " + f"{q['count']:,} frames"


def visible_sites(rows, limit=16):
    keys = list(TARGETS)
    hits = sorted(rows, key=lambda k: (-rows[k], k))
    keys.extend(k for k in hits if k not in TARGETS and rows[k] > 0.)
    return keys[:limit]


def heatmap(ax, matrix, labels, caption, change=False, show_y=True):
    high = 100
    image = ax.imshow(matrix, vmin=-high if change else 0., vmax=high,
                      cmap="RdBu_r" if change else "viridis", aspect="auto", interpolation="nearest")
    ax.set_xticks(range(len(LABELS)))
    ax.set_xticklabels(LABELS, rotation=38, ha="right", fontsize=8)
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels if show_y else [""]*len(labels), fontsize=8.6)
    ax.tick_params(length=0, pad=5)
    ax.set_title(caption, fontsize=11, pad=10)
    for (i, j), val in np.ndenumerate(matrix):
        light = abs(val) > 60 if change else val < 48
        text = "·" if val == 0 else (("+" if val > 0 else "−")+"<0.1" if change else "<0.1") \
               if abs(val) < .1 else (f"{val:+.1f}" if change else f"{val:.1f}")
        ax.text(j, i, text, color="white" if light else "#142235",
                fontsize=7.5, ha="center", va="center")
    return image


def plot_member(d, q):
    plt = pyplot()
    t = csvrows(d/"timeseries.csv")
    data = lambda k: np.array([float(r[k]) for r in t])
    ns = data("relative_ps")/1000.
    st = q["settings"]
    ink, teal, orange = "#304861", "#00786a", "#bc581e"
    fig, axes = plt.subplots(4, 1, figsize=(10.2, 9.4), constrained_layout=True)
    fig.suptitle(title(q), fontsize=14, color=ink, fontweight="bold")
    for ax in axes:
        for spine in ("top", "right"):
            ax.spines[spine].set_visible(False)
        from publication_axes import numeric_y
        numeric_y(ax)
        ax.set_axisbelow(True)
        ax.tick_params(labelsize=9)
    n = data("nHbond")
    axes[0].plot(ns, n, color="#C16150" if q["member"]=="R-Pyd" else "#51ADB2", lw=1, rasterized=True)
    axes[0].set_ylabel("Unique D–A pairs")
    axes[0].set_ylim(-.15, max(1, n.max())+.3)
    axes[0].set_yticks(np.arange(int(n.max())+1))
    axes[0].set_title(f"Direct H bonds    ·    D–A ≤ {st['DA_A']:g} Å    ·    D–H···A ≥ {st['DHA_deg']:g}°",
                      fontsize=10.5, loc="left")
    for ax, k, color in zip(axes[1:3], TARGETS, (teal, orange)):
        y = data(k+"|donor-O16_A")
        nearest = data(k.replace(":", "")+"_nearest_A")
        hits = data(k+"|donor-O16_HB").astype(bool)
        ax.plot(ns, nearest, color="#71879a", lw=.65, label="Nearest heavy atoms", rasterized=True)
        ax.plot(ns, y, color=color, lw=.75, label="Donor to O16", rasterized=True)
        ax.scatter(ns[hits], y[hits], s=6, color="#25152d", label="Qualifying bond", rasterized=True)
        ax.set_ylabel("Distance (Å)")
        ax.set_title(f"{k} {geom.DONORS[k]} to O16    ·    {100*hits.mean():.2f}% of frames",
                     loc="left", fontsize=10.5, pad=8)
    for ax in axes[:3]:
        ax.set_xlim(ns[0], ns[-1])
        ax.set_xlabel("Production-relative time (ns)", fontsize=9)
    axes[1].legend(frameon=False, loc="upper right", ncol=3, fontsize=8,
                   bbox_to_anchor=(1.01, 1.24))
    ax = axes[3]
    curves = csvrows(d/"survival.csv")
    for k, col in zip(TARGETS, (teal, orange)):
        for mode, style in (("strict", "-"), ("gap", "--")):
            use = [r for r in curves if r["level"] == "residue" and r["site"] == k and
                   r["mode"] == mode and r["survival"]]
            if use:
                label = k+" "+("strict" if mode == "strict" else "gap ≤ "+str(st["gap_frames"]))
                ax.plot([float(v["lag_ps"]) for v in use], [float(v["survival"]) for v in use],
                        color=col, ls=style, lw=1.4, label=label)
    ax.set_title("Persistence of any direct H bond to a target residue", loc="left", fontsize=10.5)
    if ax.lines:
        ax.legend(frameon=False, fontsize=8, loc="upper right", ncol=2)
    else:
        ax.text(.5, .5, "No qualifying events", ha="center", transform=ax.transAxes)
    ax.set_ylim(-.04, 1.04)
    ax.set_ylabel("Survival probability")
    ax.set_xlabel("Lag (ps)")
    figure_files(plt, fig, d/"target-dynamics")

    raw = {v["site"]: v for v in csvrows(d/"occupancy.csv")}
    sites = visible_sites({k: float(r["ANY_pct"]) for k, r in raw.items()})
    matrix = np.array([[float(raw[k][typ+"_pct"]) for typ in HISTORY] for k in sites])
    labels = [k+" "+raw[k]["residue"] for k in sites]
    fig, axes = plt.subplots(1, 2, figsize=(12.2, max(4., 2.25+.35*len(sites))),
                             gridspec_kw=dict(width_ratios=[1, 1.35]), constrained_layout=True)
    fig.suptitle(title(q), fontsize=13, fontweight="bold", color=ink)
    im = heatmap(axes[0], matrix, labels, "Interaction occupancy (%)    ·    dot = zero")
    working = {}
    for row in it.gzrows(d/"blocks.csv.gz"):
        if row["site"] in sites:
            working.setdefault(int(row["block"]), {})[row["site"]] = float(row["ANY"])
    block = np.array([[working[b][k] for b in sorted(working)] for k in sites])
    axes[1].imshow(block, vmin=0, vmax=100, aspect="auto", cmap="viridis",
                   interpolation="nearest", extent=(.5, len(working)+.5, len(sites)-.5, -.5))
    axes[1].set_yticks([])
    ticks = np.unique(np.linspace(1, len(working), min(6, len(working)), dtype=int))
    axes[1].set_xticks(ticks)
    axes[1].set_xlabel("Block number, up to "+str(st["block_frames"])+" frames per block", fontsize=9)
    axes[1].set_title("Any interaction by block (%)", fontsize=11, pad=10)
    fig.colorbar(im, ax=axes, shrink=.86, pad=.02, label="Frames (%)")
    figure_files(plt, fig, d/"occupancy")


def compare(r_out, s_out, out, *, plot=True):
    """Align original 3ABV residues on identical sampled grids, never by sorted rank."""
    dirs = [Path(v) for v in (r_out, s_out)]
    qa, qb = (verify(v) for v in dirs)
    require(qa["member"] == "R-Pyd" and qb["member"] == "S-Pyd" and
            qa["preview"] == qb["preview"] and qa["settings"] == qb["settings"] and
            qa["count"] == qb["count"] and
            qa["first"]["relative_ps"] == qb["first"]["relative_ps"] and
            qa["last"]["relative_ps"] == qb["last"]["relative_ps"],
            "Compare R then S on an identical relative grid and criteria")
    tables = [{v["site"]: v for v in csvrows(folder/"occupancy.csv")} for folder in dirs]
    r, s = tables
    require(r.keys() == s.keys() and all(r[k]["residue"] == s[k]["residue"] for k in r),
            "Incompatible receptor maps")
    records = []
    by_site = {}
    for k in r:
        a, b = (np.array([float(tab[k][typ+"_pct"]) for typ in HISTORY]) for tab in tables)
        by_site[k] = np.array([a, b, b-a])
        for typ, u, v in zip(HISTORY, a, b):
            records.append(dict(site=k, residue=r[k]["residue"], contact=typ, valid=qa["count"],
                                R_pct=u, S_pct=v, S_minus_R_pp=v-u))
    out = Path(out)
    it.p.fresh(out, *dirs)
    with tempfile.TemporaryDirectory(dir=str(out.parent), prefix="compare_") as tmp:
        d = Path(tmp)/"out"
        d.mkdir()
        table(d/"comparison.csv", records)
        if plot:
            plt = pyplot()
            sites = visible_sites({k: float(by_site[k][:2, -1].max()) for k in r})
            labels = [k+" "+r[k]["residue"] for k in sites]
            data = np.array([by_site[k] for k in sites])
            fig, axes = plt.subplots(1, 3, figsize=(14.5, max(4.8, .36*len(sites)+2.3)),
                                     constrained_layout=True)
            fig.suptitle(title(qa).replace("R-Pyd", "R-Pyd vs S-Pyd")+" each    ·    dot = zero",
                         fontsize=13, fontweight="bold", color="#304861")
            for i, caption in enumerate(("R-Pyd (%)", "S-Pyd (%)", "S minus R (percentage points)")):
                im = heatmap(axes[i], data[:, i], labels, caption, i == 2, i == 0)
                if i == 1:
                    fig.colorbar(im, ax=axes[:2], shrink=.76, pad=.01, ticks=[0, 25, 50, 75, 100])
                if i == 2:
                    fig.colorbar(im, ax=axes[2], shrink=.76, pad=.01, ticks=[-100, -50, 0, 50, 100])
            figure_files(plt, fig, d/"comparison")
        q = dict(schema=SCHEMA+"-comparison", preview=qa["preview"], count=qa["count"],
                 R_sha256=sha(dirs[0]/"result.json"), S_sha256=sha(dirs[1]/"result.json"))
        seal(d, q)
        it.p.commit(d, out)
    return q


def cli():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="stage", required=True)
    p = sub.add_parser("preview")
    p.add_argument("--source", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--member", choices=["R-Pyd", "S-Pyd"], required=True)
    p.add_argument("--limit", type=int, default=500)
    p = sub.add_parser("verify")
    p.add_argument("--out", required=True, type=Path)
    p = sub.add_parser("compare")
    p.add_argument("--r", required=True, type=Path)
    p.add_argument("--s", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    a = parser.parse_args()
    if a.stage == "preview":
        m = read(a.source/"manifest.json")
        require(m["synthetic_only"] and m["schema"] == it.p.SCHEMA, "Expected P2.8.1 preview")
        c = mo.setup(a.source/a.member, m, a.member)
        frames = ((ix, x) for ix, x, _, _ in it.p.decoded(a.source, m, a.member))
        dt = c.clock["dt_ps"]*c.clock["intervals_steps"]["nstxout-compressed"]
        q = analyze(c, islice(frames, a.limit), a.out, interval_ps=dt, preview=True)
    elif a.stage == "verify":
        q = verify(a.out)
    else:
        q = compare(a.r, a.s, a.out)
    print(q["schema"], q["count"], "frames", a.out)


if __name__ == "__main__":
    cli()

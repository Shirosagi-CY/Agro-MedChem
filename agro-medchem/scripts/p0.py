"""Batch P0 ligand preparation. All output is written under a dedicated run."""
import argparse
import csv
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from datetime import datetime
from pathlib import Path

from inputs import discover, INPUTS, OUTPUTS, MARKER

CAP = 50
STATE = Path.home() / ".agro-medchem"
COLUMNS = ["name", "source", "record", "status", "error", "review_reasons", "warnings",
           "forcefield", "converged", "initial_kcal_mol", "final_kcal_mol", "delta_kcal_mol",
           "atoms", "bonds", "added_H", "input_centers", "centers", "formula", "charge",
           "mw", "logp", "hbd", "hba", "tpsa_A2", "rotatable", "ro5_violations",
           "smiles", "files"]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def atomic(path, data):
    temp = path.with_name("." + path.name + ".tmp")
    with temp.open("w", encoding="utf-8", newline="\n") as f:
        if not isinstance(data, str):
            data = json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
        f.write(data)
    os.replace(temp, path)


def tools():
    from rdkit import rdBase
    exe = os.environ.get("OBABEL") or "obabel"
    exe = shutil.which(exe)
    if not exe:
        raise ValueError("Install Open Babel CLI and put obabel on PATH or set OBABEL")
    proc = subprocess.run([exe, "-V"], capture_output=True, timeout=15, check=True)
    return dict(obabel=str(Path(exe).resolve()), version=(proc.stdout or proc.stderr).decode(
        errors="replace").strip(), python=platform.python_version(),
        platform=platform.system(), rdkit=rdBase.rdkitVersion, max_active=CAP)


@contextmanager
def claim(path):
    # Each lock is released by the OS on process exit, including abnormal exit.
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a+b") as lock:
        lock.seek(0)
        if os.name == "nt":
            import msvcrt
            try:
                msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
            except OSError:
                yield False
                return
        else:
            import fcntl
            try:
                fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                yield False
                return
        yield True


@contextmanager
def molecule_slot():
    # Cross-process cap for P0 workers sharing the same local user account.
    folder = STATE / "slots"
    start = (os.getpid() + threading.get_ident() // 4) % CAP
    while True:
        for i in range(CAP):
            with claim(folder / f"{(start+i) % CAP}.lock") as acquired:
                if acquired:
                    yield
                    return
        time.sleep(.25)


def process(rec, out, exe, opts, resume):
    from chemistry import Review, optimize, convert
    detail = out / "records" / (rec.name + ".json")
    if resume and detail.is_file():
        prior = json.loads(detail.read_text(encoding="utf-8"))
        if prior["status"] == "PASS":
            for name, value in prior["hashes"].items():
                if not (out / name).is_file() or digest(out / name) != value:
                    raise ValueError(f"Result edited or missing: {name}. Use a fresh --out.")
            return prior
    report = dict(rec.info(), files=[], hashes={})
    with molecule_slot():
        try:
            mol = optimize(rec, exe, opts, report)
            generated = convert(rec, mol, exe, opts["formats"], report)
            report["status"] = "REVIEW" if report["review_reasons"] else "PASS"
            base = "review" if report["status"] == "REVIEW" else "ready"
            for ext, text in generated.items():
                rel = f"{base}/{rec.name}.{ext}"
                atomic(out / rel, text)
                report["files"].append(rel)
                report["hashes"][rel] = digest(out / rel)
        except Review as exc:
            report["status"] = "REVIEW"
            report["review_reasons"].append(str(exc))
        except Exception as exc:
            report.update(status="ERROR", error=f"{type(exc).__name__}: {exc}")
    atomic(detail, report)
    return report


def csv_cell(v):
    if isinstance(v, (dict, list)):
        return json.dumps(v, ensure_ascii=False)
    if isinstance(v, str) and v.startswith(("=", "+", "-", "@", "\t", "\r")):
        return "'" + v
    return v


def execute(args, records, out):
    import chemistry
    info = tools()
    opts = dict(formats=args.formats, seed=args.seed, forcefield=args.ff, max_iters=args.max_iters)
    spec = dict(environment=info, options=opts,
                root=str(args.input.resolve()) if args.input else None,
                code={file.name: digest(file) for file in Path(__file__).resolve().parent.glob("*.py")},
                records=[rec.info() for rec in records])
    marker = out / MARKER
    if args.resume:
        if not marker.is_file() or json.loads(marker.read_text(encoding="utf-8")) != spec:
            raise ValueError("Cannot resume: run manifest, inputs, environment or parameters differ")
    else:
        if out.exists() and any(out.iterdir()):
            raise ValueError("Output not empty. Use a new directory or --resume for an identical run.")
        out.mkdir(parents=True, exist_ok=True)
        with marker.open("x", encoding="utf-8") as f:
            json.dump(spec, f, indent=2, ensure_ascii=False)
    with claim(out / ".run.lock") as acquired:
        if not acquired:
            raise ValueError("Another process is using this output directory")
        for sub in ("ready", "review", "records"):
            (out / sub).mkdir(exist_ok=True)
        n = min(len(records), args.workers)
        def work(rec):
            return process(rec, out, info["obabel"], opts, args.resume)
        with ThreadPoolExecutor(max_workers=n) as workers:
            reports = list(workers.map(work, records))
        tmp = out / ".summary.tmp"
        with tmp.open("w", encoding="utf-8-sig", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=COLUMNS)
            writer.writeheader()
            for report in reports:
                writer.writerow({k: csv_cell(report.get(k, "")) for k in COLUMNS})
        os.replace(tmp, out / "summary.csv")
        stats = {s: sum(r["status"] == s for r in reports) for s in ("PASS", "REVIEW", "ERROR")}
        stats.update(total=len(records), workers=n, output=str(out), **info)
        atomic(out / "run.json", stats)
        print(json.dumps(stats, ensure_ascii=False, indent=2))
        return 1 if stats["ERROR"] or stats["REVIEW"] else 0


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    sub.add_parser("doctor", help="Check Python/RDKit and the Open Babel executable")
    scan = sub.add_parser("scan", help="List records and output stems without calculation")
    run = sub.add_parser("run", help="Pre-optimize, check and convert")
    for parser in (scan, run):
        parser.add_argument("--input", type=Path, help="Folder (default: current unless inline only)")
        parser.add_argument("--recursive", action="store_true")
        parser.add_argument("--include", nargs="+", type=lambda s: s.lower().lstrip("."),
                            choices=sorted(INPUTS), help="Only these extensions")
        parser.add_argument("--smiles", action="append", default=[], help="Repeat 'SMILES [name]'")
    run.add_argument("--formats", nargs="+", choices=OUTPUTS, default=["sdf", "mol2"])
    run.add_argument("--out", type=Path, help="Fresh run directory")
    run.add_argument("--resume", action="store_true")
    run.add_argument("--ff", choices=["auto", "MMFF94", "MMFF94s", "UFF"], default="auto")
    run.add_argument("--workers", type=int, default=min(os.cpu_count() or 1, 4))
    run.add_argument("--max-iters", type=int, default=1000)
    run.add_argument("--seed", type=int, default=20261225)
    args = p.parse_args()
    try:
        if args.command == "doctor":
            import chemistry
            print(json.dumps(tools(), indent=2, ensure_ascii=False))
            return 0
        if args.input is None and not args.smiles:
            args.input = Path.cwd()
        out = None
        if args.command == "run":
            if not 1 <= args.workers <= CAP:
                p.error("--workers must be in 1..50. Excess records are queued automatically.")
            if args.max_iters < 1 or not 0 <= args.seed < 2**31:
                p.error("Expected positive max-iters and nonnegative 31-bit seed")
            if args.resume and args.out is None:
                p.error("--resume needs --out")
            args.formats = list(dict.fromkeys(args.formats))
            out = (args.out or ((args.input or Path.cwd()) /
                   datetime.now().strftime("p0-%Y%m%d-%H%M%S-%f"))).resolve()
        records = discover(args.input, args.recursive, args.include, args.smiles, out)
        if not records:
            raise ValueError("No supported molecule records found")
        if args.command == "scan":
            print(json.dumps([r.info() for r in records], ensure_ascii=False, indent=2))
            return 0
        return execute(args, records, out)
    except (OSError, ImportError, subprocess.SubprocessError, ValueError) as error:
        p.error(str(error))


if __name__ == "__main__":
    sys.exit(main())

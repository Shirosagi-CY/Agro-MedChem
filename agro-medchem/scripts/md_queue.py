"""Persistent FIFO for ready-to-run GROMACS .tpr files. No shell commands."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import sqlite3
import subprocess
import sys
from datetime import datetime, timezone

from p0 import claim, STATE


def now():
    return datetime.now(timezone.utc).isoformat()


def checksum(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def insert(con, paths):
    items = []
    for path in paths:
        path = path.resolve(strict=True)
        if not path.is_file() or path.suffix.lower() != ".tpr" or not path.stat().st_size:
            raise ValueError(f"Expected a nonempty TPR: {path}")
        items.append((str(path), checksum(path), now()))
    with con:
        for item in items:
            con.execute("INSERT INTO jobs(tpr,sha256,submitted) VALUES (?,?,?)", item)


def consume(con, folder, args):
    if con.execute("SELECT id FROM jobs WHERE state='running'").fetchone():
        raise ValueError("Interrupted job detected. Verify mdrun has stopped before marking it stopped.")
    exe = shutil.which(args.gmx)
    if not exe:
        raise ValueError("gmx not found, use --gmx PATH")
    failed = False
    while True:
        job = con.execute("SELECT * FROM jobs WHERE state='queued' ORDER BY id LIMIT 1").fetchone()
        if job is None:
            break
        jid = job["id"]
        dest = folder / f"job-{jid:06d}"
        with con:
            con.execute("UPDATE jobs SET state='running', started=?, output=? WHERE id=?",
                        (now(), str(dest), jid))
        try:
            dest.mkdir()
            local = dest / "input.tpr"
            shutil.copyfile(job["tpr"], local)
            if checksum(local) != job["sha256"]:
                raise ValueError("TPR changed since submission")
            command = [str(Path(exe).resolve()), "mdrun", "-s", local.name, "-deffnm", "md",
                       "-nb", args.nb, "-ntmpi", "1", "-ntomp", str(args.threads)]
            (dest / "command.json").write_text(json.dumps(command, ensure_ascii=False), encoding="utf8")
            with (dest / "console.log").open("xb") as log:
                run = subprocess.run(command, cwd=dest, stdin=subprocess.DEVNULL,
                                     stdout=log, stderr=subprocess.STDOUT)
            if run.returncode:
                raise ValueError(f"mdrun returned {run.returncode}. Inspect console.log.")
            for name in ("md.log", "md.edr", "md.gro"):
                if not (dest / name).stat().st_size:
                    raise ValueError("Empty " + name)
            state, reason = "finished", None
        except (OSError, ValueError, subprocess.SubprocessError) as exc:
            state, reason, failed = "failed", str(exc), True
        with con:
            con.execute("UPDATE jobs SET state=?,reason=?,ended=? WHERE id=?",
                        (state, reason, now(), jid))
        if args.one:
            break
    return int(failed)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--queue", type=Path, default=STATE / "md")
    sub = parser.add_subparsers(dest="action", required=True)
    sub.add_parser("add").add_argument("tpr", type=Path, nargs="+")
    sub.add_parser("list")
    worker = sub.add_parser("work")
    worker.add_argument("--gmx", default="gmx")
    worker.add_argument("--threads", type=int, default=min(os.cpu_count() or 1, 4))
    worker.add_argument("--nb", choices=["auto", "cpu", "gpu"], default="auto")
    worker.add_argument("--one", action="store_true")
    stop = sub.add_parser("mark-stopped", help="After checking that an orphaned mdrun has stopped")
    stop.add_argument("id", type=int)
    stop.add_argument("--confirmed-stopped", action="store_true", required=True)
    args = parser.parse_args()
    folder = args.queue.resolve()
    folder.mkdir(parents=True, exist_ok=True)
    con = sqlite3.connect(str(folder / "queue.sqlite3"), timeout=20)
    con.row_factory = sqlite3.Row
    try:
        con.execute("""CREATE TABLE IF NOT EXISTS jobs(
            id INTEGER PRIMARY KEY AUTOINCREMENT, tpr TEXT, sha256 TEXT, submitted TEXT,
            state TEXT DEFAULT 'queued', started TEXT, ended TEXT, output TEXT, reason TEXT
        )""")
        code = 0
        if args.action == "add":
            insert(con, args.tpr)
        elif args.action in ("work", "mark-stopped"):
            with claim(STATE / "md-worker.lock") as acquired:
                if not acquired:
                    raise ValueError("An MD worker is already active for this user")
                if args.action == "work":
                    if (STATE / "p253-active.json").exists():
                        raise ValueError("Interrupted staged EM. Verify the worker has stopped before resuming P2.5.3.")
                    if args.threads < 1:
                        raise ValueError("Expected a positive thread count")
                    code = consume(con, folder, args)
                else:
                    with con:
                        row = con.execute("UPDATE jobs SET state='stopped',ended=? "
                                          "WHERE id=? AND state='running'", (now(), args.id))
                        if row.rowcount != 1:
                            raise ValueError("No corresponding running job")
        print(json.dumps([dict(r) for r in con.execute("SELECT * FROM jobs ORDER BY id")],
                         ensure_ascii=False, indent=2))
        return code
    except (OSError, ValueError, sqlite3.Error) as e:
        parser.error(str(e))
    finally:
        con.close()


if __name__ == "__main__":
    sys.exit(main())

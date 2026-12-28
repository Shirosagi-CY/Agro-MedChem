"""Small molecule discovery. No input path is passed to a shell."""
import csv
import hashlib
import io
import os
import re
from dataclasses import dataclass
from pathlib import Path

ALIASES = {"ml2": "mol2", "sd": "sdf", "can": "smi", "smiles": "smi",
           "gau": "gjf", "gjc": "gjf", "com": "gjf"}
INPUTS = set(ALIASES) | {"mol2", "sdf", "mol", "gjf", "smi", "csv", "xyz", "pdb"}
OUTPUTS = ("sdf", "mol2", "gjf", "xyz", "pdb", "smi")
MARKER = ".agro-medchem-run.json"


@dataclass
class Record:
    source: str
    index: int
    kind: str
    data: str
    name: str
    error: str = ""

    def info(self):
        return dict(source=self.source, record=self.index, input_type=self.kind,
                    name=self.name, input_sha256=hashlib.sha256(self.data.encode()).hexdigest(),
                    read_error=self.error)


def safe_stem(value):
    # Include Windows-reserved names and separators even on Linux.
    name = re.sub(r'[<>:"/\\|?*\x00-\x1f]', "_", value).strip(" .")[:100].rstrip(" .")
    if re.match(r'^(CON|PRN|AUX|NUL|COM[1-9]|LPT[1-9])(\.|$)', name, re.I):
        name = "_" + name
    return name or "molecule"


def split_file(path, source):
    ext = path.suffix[1:].lower()
    fmt = ALIASES.get(ext, ext)
    raw = path.read_bytes()
    if ext == "com" and (b"\0" in raw or b"#" not in raw[:4096]):
        return
    try:
        text = raw.decode("utf-8-sig")
    except UnicodeDecodeError:
        text = raw.decode("gb18030")
    text = text.replace("\r\n", "\n").replace("\r", "\n")
    stem = path.stem
    parts = []
    if fmt == "csv":
        table = csv.DictReader(io.StringIO(text, newline=""), strict=True)
        fields = {s.strip().casefold(): s for s in table.fieldnames or []}
        if "smiles" not in fields:
            return
        key = next((fields[k] for k in ("id", "name", "compound_id", "编号", "名称")
                    if k in fields), "")
        for row in table:
            parts.append(((row.get(fields["smiles"]) or "").strip(),
                          (row.get(key) or "").strip()))
        fmt = "smi"
    elif fmt == "smi":
        for line in text.splitlines():
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            split = line.split(None, 1)
            if not parts and split[0].lower() == "smiles":
                continue
            parts.append((split[0], split[1].strip() if len(split) > 1 else ""))
    elif fmt == "sdf":
        # Strip only delimiters. An empty first line is a valid MDL title.
        parts = [(p, "") for p in re.split(r"(?m)^\$\$\$\$[ \t]*(?:\n|$)", text) if p.strip()]
    elif fmt == "mol2":
        pos = [m.start() for m in re.finditer(r"(?m)^@<TRIPOS>MOLECULE\b", text)]
        for start, end in zip(pos, pos[1:] + [len(text)]):
            parts.append((text[start:end], ""))
    else:
        parts = [(text, "")]
    if not parts:
        yield Record(source, 1, fmt, text, stem, "empty or invalid molecule file")
    for i, (block, label) in enumerate(parts, 1):
        name = label or (stem if len(parts) == 1 else f"{stem}__{i:04}")
        yield Record(source, i, fmt, block, name)


def discover(root, recursive, include, smiles, out=None):
    records = []
    if root is not None:
        root = root.resolve()
        if not root.is_dir():
            raise ValueError(f"Input directory not found: {root}")
        if (root / MARKER).exists():
            raise ValueError("Choose a source directory, not a previously generated run")
        def walk_error(exc):
            raise exc
        for directory, folders, names in os.walk(root, onerror=walk_error):
            parent = Path(directory)
            folders[:] = sorted(d for d in folders if recursive and not d.startswith(".")
                                and not (parent / d / MARKER).exists()
                                and (parent / d).resolve() != out)
            for filename in sorted(names, key=lambda n: (n.casefold(), n)):
                path = parent / filename
                ext = path.suffix[1:].lower()
                if ext not in (include or INPUTS) or path.is_symlink():
                    continue
                source = path.relative_to(root).as_posix()
                try:
                    records.extend(list(split_file(path, source)))
                except (OSError, ValueError, csv.Error) as exc:
                    records.append(Record(source, 1, ext, "", path.stem, str(exc)))
    for i, value in enumerate(smiles, 1):
        parts = value.strip().split(None, 1)
        label = parts[1] if len(parts) > 1 else f"smiles_{i:04}"
        records.append(Record("<inline>", i, "smi", parts[0] if parts else "", label))
    used = set()
    for rec in records:
        base = safe_stem(rec.name)
        name = base
        if name.casefold() in used:
            name = base + "__" + rec.kind
        i = 2
        while name.casefold() in used:
            name = f"{base}__{rec.kind}_{i}"
            i += 1
        rec.name = name
        used.add(name.casefold())
    return records

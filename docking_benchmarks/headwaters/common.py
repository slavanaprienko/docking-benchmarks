"""Shared, deterministic file formats. Checking a release needs only the standard library."""

from collections import defaultdict
from hashlib import sha256
import csv
import gzip
import json
from pathlib import Path
import re

DATA = Path(__file__).resolve().parents[2] / "datasets"
FROZEN = DATA / "headwaters"
ORIGINAL = ("astex", "posex", "posebusters", "tide", "wierbowski")
ADDED = ("posex-added", "tide-added", "wierbowski-added")
COMPANION = ("astex-reverse", "redocking")
ROLES = ("train", "validation", "test")
# The PDB's retired records for 2CDD and 7D6O name duplicates without a formal successor.
ALIASES = {"2CDD": "2BT0", "7D6O": "8J79"}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    h = sha256()
    with Path(path).open("rb") as stream:
        while block := stream.read(1 << 20):
            h.update(block)
    return h.hexdigest()


def ordered(obj):
    return json.dumps(obj, separators=(",", ":"), sort_keys=True, allow_nan=False)


def key(*items):
    return sha256(ordered(items).encode()).hexdigest()


def write_json(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")


def write_rows(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", filename="", mtime=0) as out:
        for row in rows:
            out.write((ordered(row) + "\n").encode("ascii"))


def records(path):
    with gzip.open(path, "rt", encoding="ascii") as stream:
        yield from map(json.loads, stream)


def table(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def write_table(path, rows, fields=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as out:
        w = csv.DictWriter(out, fieldnames=fields or list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def index(rows, name):
    out = {}
    for row in rows:
        k = row[name]
        require(k not in out and k, f"Duplicate or empty {name} {k!r}")
        out[k] = row
    return out


def panels():
    entries = table(DATA / "metadata/entries.csv")
    require(len(entries) == 3612, "The benchmark snapshot has changed")
    index(({"id": (r["panel"], r["case"])} for r in entries), "id")
    require({r["panel"] for r in entries} == set(ORIGINAL + ADDED + COMPANION), "Unknown panel")
    return entries


def endpoints(row):
    ids = {row["receptor"], row["reference"]}
    ids.update(re.findall(r"\b[A-Z0-9]{4}\b", row.get("successors", "")))
    ids.update(ALIASES[i] for i in tuple(ids) if i in ALIASES)
    return ids


def components(rows, keys):
    """Union transitive links, including multi-chain and multi-entry examples."""
    parent = {}
    owners = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for label, row in sorted(rows.items()):
        a = find(label)
        for k in sorted(keys(row)):
            b = find(owners.setdefault(k, label))
            parent[max(a, b)] = min(a, b)
            a = min(a, b)
    groups = defaultdict(list)
    for label in sorted(rows):
        groups[find(label)].append(label)
    return dict(groups)

"""Fingerprints for the three allowed input files. Never include a native ligand by accident."""

import argparse
import hashlib
import json
import math
from pathlib import Path

from .common import digest, index, ordered, records, require, write_rows

FILES = ("protein.pdb", "query.sdf", "box.json")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def bounds(native):
    """Receptor marker bounding box, in Å. A redock is a separate, explicitly known-site control."""
    rows = native.splitlines()
    require(b"V2000" in rows[3] and native.count(b"$$$$") == 1, "Invalid PDB marker")
    count = int(rows[3][:3])
    coords = [[float(r[k : k + 10]) for k in (0, 10, 20)] for r in rows[4 : 4 + count]]
    require(len(coords) == count > 0 and all(math.isfinite(x) for p in coords for x in p), "Bad marker")
    center, size = [], []
    for dim in zip(*coords):
        center.append(round((max(dim) + min(dim)) / 2, 5))
        size.append(round(max(20.0, max(dim) - min(dim) + 8.0), 5))
    return [center, size]


def anonymous_query(blob):
    # Keep the registered coordinates and connectivity. Strip names, source paths and tags.
    lines = blob.replace(b"\r", b"").splitlines()
    require(len(lines) > 4 and lines.count(b"M  END") == 1 and lines.count(b"$$$$") <= 1, "Invalid query")
    end = lines.index(b"M  END")
    # The frozen Wierbowski and Tide starts use a single MDL mol block.
    require(
        (b"$$$$" in lines and lines.index(b"$$$$") > end)
        or not any(line.strip() for line in lines[end + 1 :]),
        "Unexpected query trailer",
    )
    return b"\n".join([b"", b"     RDKit          3D", b"", *lines[3 : end + 1], b"$$$$", b""])


def source_files(folder, row):
    for f, expected in row["files"].items():
        require(digest(folder / f) == expected, f"Unregistered source {row['pdb']}/{f}")
    native = (folder / "native.sdf").read_bytes()
    if "/" in row["pdb"]:
        center, size = json.loads((folder / "box.json").read_bytes())
    else:
        center, size = bounds(native)
    require(
        len(center) == len(size) == 3 and all(map(math.isfinite, center + size)) and min(size) > 0,
        "Malformed box",
    )
    protein = (folder / "protein.pdb").read_bytes().splitlines()
    records_only = [r for r in protein if r.startswith((b"ATOM  ", b"HETATM", b"TER   "))]
    require(len(records_only) >= 30, "Missing receptor atoms")
    return {
        "protein.pdb": b"\n".join([*records_only, b"END", b""]),
        "query.sdf": anonymous_query((folder / "query.sdf").read_bytes()),
        "box.json": (ordered([center, size]) + "\n").encode(),
    }


def resources(roots):
    for root in roots:
        for row in records(root / "structures.jsonl.gz"):
            if row["status"] != "pass":
                continue
            name = row["pdb"]
            blobs = source_files(root / name, row)
            yield dict(
                id=name, files={k: sha(v) for k, v in blobs.items()}, native=row["files"]["native.sdf"]
            )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("added", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    rows = index(resources((a.source, a.added)), "id")
    write_rows(a.output / "resources.jsonl.gz", [rows[k] for k in sorted(rows)])
    print("Registered", len(rows), "prepared inputs")

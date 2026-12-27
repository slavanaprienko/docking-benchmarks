"""Create a content-addressed training package or separate engine and judge packages."""

import argparse
from functools import lru_cache
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from .common import FROZEN, ROLES, digest, index, key, ordered, records, require, table
from .frames import project
from .reader import PoseData, INPUTS
from .resources import sha, source_files
from .selection import inputs, weights


def read_role(atlas, role):
    require(role in ROLES, "Unknown split")
    rows = table(atlas / f"{role}.csv")
    require(rows and all(r["role"] == role for r in rows), "Mixed or missing role")
    index(rows, "id")
    return rows


def manifest(atlas, role, kind):
    samples = read_role(atlas, role)
    resources = index(records(atlas / "resources.jsonl.gz"), "id")
    require(
        (role == "train" and kind == "training")
        or (role in ("validation", "test") and kind in ("inputs", "key")),
        "Invalid role and payload",
    )
    cases, balanced = [], weights(samples)
    for row in samples:
        values = inputs(resources, row["query_unit"], row["receptor_unit"])
        require(key(*values) == row["input_sha256"], "Different input triple")
        files = dict(zip(INPUTS, values)) if kind != "key" else {}
        item = dict(id=row["id"], files=files)
        if kind != "inputs":
            item.update(
                task=row["task"], weight=balanced[row["id"]], group=row["group"], source=row["source"]
            )
            files["truth.sdf"] = row["truth_sha256"]
        cases.append(item)
    return dict(format="headwaters/1", role=role, kind=kind, cases=cases)


def validate(data, atlas, role, kind, full=True):
    require(data.manifest == manifest(atlas, role, kind), "Wrong roles, roster, labels or inputs")
    if full:
        data.verify()


def add(z, name, data):
    item = ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
    item.create_system = 3
    item.external_attr = 0o100644 << 16
    z.writestr(item, data, compress_type=ZIP_DEFLATED, compresslevel=5)


def sources(atlas):
    return {
        **index(records(atlas / "structures.jsonl.gz"), "pdb"),
        **index(records(atlas / "added.jsonl.gz"), "id"),
    }


def write(atlas, role, base, additions, dest):
    """Build only the assigned role, reading no coordinates outside it."""
    require(not dest.exists(), f"Output already exists {dest}")
    selected = read_role(atlas, role)
    inputs_meta = sources(atlas)
    needed = {s[f] for s in selected for f in ("query_unit", "receptor_unit")}
    frames = {
        (r["query"], r["receptor"]): r["transform"]
        for r in records(atlas / "projections.jsonl.gz")
        if r["query"] in needed and r["receptor"] in needed
    }
    dest.mkdir(parents=True)

    def folder(unit):
        require(unit in needed, "Reading beyond the assigned role")
        if "/" in unit:
            require(role == "train" and additions is not None, "Eligible extension inputs required")
            return additions / unit
        return base / unit

    @lru_cache(maxsize=48)
    def native(unit):
        data = (folder(unit) / "native.sdf").read_bytes()
        require(sha(data) == inputs_meta[unit]["files"]["native.sdf"], "Changed native label")
        return data

    for kind in ["training"] if role == "train" else ["inputs", "key"]:
        packet = dest / f"{kind}.zip"
        seen = set()
        info = manifest(atlas, role, kind)
        with ZipFile(packet, "x") as archive:
            add(archive, "index.json", (ordered(info) + "\n").encode())

            def put(blob):
                tag = sha(blob)
                if tag not in seen:
                    add(archive, "files/" + tag, blob)
                    seen.add(tag)

            if kind != "key":
                required = {b for r in info["cases"] for name, b in r["files"].items() if name in INPUTS}
                for label in sorted(needed):
                    for blob in source_files(folder(label), inputs_meta[label]).values():
                        if sha(blob) in required:
                            put(blob)
            if kind != "inputs":
                for case in selected:
                    q, p = case["query_unit"], case["receptor_unit"]
                    truth = native(q) if q == p else project(native(q), frames[q, p])
                    require(sha(truth) == case["truth_sha256"], f"Reference mismatch {case['id']}")
                    put(truth)
        with PoseData(packet) as data:
            validate(data, atlas, role, kind)
        print(role, kind, len(info["cases"]), digest(packet), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("role", choices=ROLES)
    p.add_argument("structures", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--added", type=Path)
    p.add_argument("--atlas", type=Path, default=FROZEN)
    a = p.parse_args()
    write(a.atlas, a.role, a.structures, a.added, a.output)

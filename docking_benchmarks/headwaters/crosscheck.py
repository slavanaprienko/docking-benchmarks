"""Apply the pinned evaluator to each transferred reference in the non-native protein."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import multiprocessing as mp
from pathlib import Path
from tempfile import TemporaryDirectory

from ..poses import make_evaluator, score_pose
from ..protocol import FLAGS
from .common import digest, index, key, records, require, write_rows
from .frames import project

_evaluator = None


def start():
    global _evaluator
    _evaluator = make_evaluator()


def check_query(item):
    """One worker per group lets PoseBusters reuse its seeded reference energies."""
    root, q, rows = item
    raw = (root / q / "native.sdf").read_bytes()
    codes = []
    with TemporaryDirectory() as tmp:
        label = Path(tmp) / "transferred.sdf"
        for row in rows:
            p = row["receptor"]
            blob = project(raw, row["transform"])
            label.write_bytes(blob)
            try:
                score = score_pose(_evaluator, root / p, label, label)
            except (ValueError, RuntimeError, IndexError, KeyError, AssertionError) as exc:
                failed = ["error_" + type(exc).__name__]
            else:
                failed = [k for k in FLAGS if not score["flags"][k]]
                if score["rmsd"] is None or score["rmsd"] > 1.0e-3:
                    failed.append("self_rmsd")
            codes.append(dict(query=q, receptor=p, failed=failed, truth=sha256(blob).hexdigest()))
    return codes


def checkpoint(cache, signature, rows, batch=None):
    """Only reuse a complete per-query result for the same evaluator and source bytes."""
    path = cache / (signature + ".jsonl.gz")
    if batch is None:
        if not path.exists():
            return None
        metadata, *cached = records(path)
        require(metadata == {"checksum": key(signature, cached)}, "Changed cross-check cache")
    else:
        cached = batch
    require(
        [(v["query"], v["receptor"]) for v in rows] == [(v["query"], v["receptor"]) for v in cached],
        "Mismatched cross-check checkpoint",
    )
    if batch is not None:
        with TemporaryDirectory(dir=cache) as tmp:
            temporary = Path(tmp) / "batch.gz"
            write_rows(temporary, [{"checksum": key(signature, batch)}, *batch])
            temporary.replace(path)
    return cached


def run(root, alignments, output, workers, cache=None):
    require(not output.exists(), f"Output already exists {output}")
    manifest = index(records(root / "structures.jsonl.gz"), "pdb")
    groups = defaultdict(list)
    for r in records(alignments):
        groups[r["query"]].append(r)
    for p in set(groups) | {r["receptor"] for g in groups.values() for r in g}:
        for f in ("native.sdf", "protein.pdb"):
            require(digest(root / p / f) == manifest[p]["files"][f], f"Changed {p}/{f}")
    make_evaluator()
    jobs = sorted(groups.items(), key=lambda x: (-len(x[1]), x[0]))
    checks = []
    if cache:
        cache.mkdir(exist_ok=True, parents=True)
    module = Path(__file__).parent
    version = key(
        *(digest(module / x) for x in ("crosscheck.py", "frames.py", "../poses.py", "../protocol.py"))
    )
    complete = 0
    with ProcessPoolExecutor(workers, mp_context=mp.get_context("spawn"), initializer=start) as pool:
        pending = {}
        for q, rows in jobs:
            tag = key(
                version,
                rows,
                manifest[q]["files"]["native.sdf"],
                [manifest[r["receptor"]]["files"]["protein.pdb"] for r in rows],
            )
            saved = checkpoint(cache, tag, rows) if cache else None
            if saved is not None:
                checks.extend(saved)
                complete += 1
            else:
                pending[pool.submit(check_query, (root, q, rows))] = (tag, rows)
        if complete:
            print(f"Resumed {complete}/{len(jobs)} checked queries", flush=True)
        for future in as_completed(pending):
            batch = future.result()
            if cache:
                tag, rows = pending[future]
                checkpoint(cache, tag, rows, batch)
            checks.extend(batch)
            complete += 1
            if complete % 50 == 0:
                print(f"Checked {complete}/{len(jobs)} queries and {len(checks)} labels", flush=True)
    output.parent.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(dir=output.parent) as tmp:
        temporary = Path(tmp) / "all.gz"
        write_rows(temporary, sorted(checks, key=lambda r: (r["query"], r["receptor"])))
        temporary.replace(output)
    print(len(checks), "labels,", sum(not r["failed"] for r in checks), "pass")
    print(Counter(s for r in checks for s in r["failed"]))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("alignments", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--cache", type=Path)
    a = p.parse_args()
    run(a.root, a.alignments, a.output, a.workers, a.cache)

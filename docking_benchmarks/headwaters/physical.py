"""Check experimental labels with the same twenty tests used by the benchmark scorer.

Run in the pinned scoring environment. No predicted pose or method result enters this step.
"""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp
from pathlib import Path
from tempfile import TemporaryDirectory

from ..poses import make_evaluator, score_pose
from ..protocol import FLAGS
from .common import digest, records, require, write_rows

_evaluator = None


def start():
    global _evaluator
    _evaluator = make_evaluator()


def evaluate(item):
    path, row = item
    sample = path / row["pdb"]
    label = sample / "native.sdf"
    for f in ("native.sdf", "protein.pdb", "query.sdf"):
        require(digest(sample / f) == row["files"][f], f"Changed input {sample}/{f}")
    results = []
    try:
        with TemporaryDirectory() as tmp:
            for part in label.read_bytes().replace(b"\r\n", b"\n").split(b"$$$$\n"):
                if not part.strip():
                    continue
                single = Path(tmp) / "reference.sdf"
                single.write_bytes(part + b"$$$$\n")
                results.append(score_pose(_evaluator, sample, single, single))
    except (ValueError, RuntimeError, IndexError, KeyError, AssertionError) as exc:
        return {"pdb": row["pdb"], "failed": ["error_" + type(exc).__name__]}
    require(len(results) == row.get("references", 1), "Incomplete reference file")
    failed = [k for k in FLAGS if not all(score["flags"][k] for score in results)]
    if any(score["rmsd"] is None or score["rmsd"] > 1.0e-3 for score in results):
        failed.append("self_rmsd")
    return {"pdb": row["pdb"], "failed": failed}


def run(root, output, workers):
    require(not output.exists(), f"Output already exists {output}")
    rows = [r for r in records(root / "structures.jsonl.gz") if r["status"] == "pass"]
    make_evaluator()
    with ProcessPoolExecutor(
        workers, mp_context=mp.get_context("spawn"), initializer=start, max_tasks_per_child=250
    ) as pool:
        checks = []
        for r in pool.map(evaluate, ((root, r) for r in rows), chunksize=3):
            checks.append(r)
            if len(checks) % 100 == 0:
                print(f"Checked {len(checks)}/{len(rows)} native labels", flush=True)
    write_rows(output, sorted(checks, key=lambda r: r["pdb"]))
    print(len(rows), "labels,", sum(not r["failed"] for r in checks), "pass")
    print(Counter(s for r in checks for s in r["failed"]))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--workers", type=int, default=1)
    a = p.parse_args()
    run(a.root, a.output, a.workers)

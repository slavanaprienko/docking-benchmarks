"""Show the registered inputs, CPU commands and first-pose measurements for one case."""

import argparse
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
import shlex

from .cpu.launch import METHODS, engine_command
from .fingerprints import hashes
from .run import SUITE

ROOT = Path(__file__).resolve().parents[1]
LABELS = {"vina": "AutoDock Vina", "qvina2": "QuickVina 2", "gnina": "GNINA fast",
          "ensemble": "GNINA default", "smina": "smina"}


def boxes(root=ROOT):
    values = {}
    with (root / "datasets/boxes.csv").open() as stream:
        for row in csv.DictReader(stream):
            key = row["case"]
            coords = [[json.loads(row[prefix + "_" + axis]) for axis in "xyz"]
                      for prefix in ("center", "size")]
            if (key in values or row["panel"] not in SUITE or
                    not all(type(n) in (int, float) and math.isfinite(n) for xyz in coords for n in xyz)
                    or min(coords[1]) <= 0):
                raise ValueError(f"Invalid or repeated search box for {key}")
            values[key] = row["panel"], coords
    return values


def verify_boxes(root, expected):
    data = boxes(root)
    if data.keys() != expected:
        raise ValueError("Search boxes do not cover the registered cases")
    pins = {name: hashes(name, data=root / "datasets") for name in (*SUITE, "repairs")}
    for key, (panel, coords) in data.items():
        path = f"inputs/{key}/box.json"
        value = sha256(json.dumps(coords).encode()).hexdigest()
        if value != pins["repairs"].get(path, pins[panel].get(path)):
            raise ValueError(f"Search box differs from the prepared file for {key}")


def command(key, panel, bounds, method):
    """Keep the published work directory layout independent of installation paths."""
    source = Path("work/inputs") / panel / "inputs" / key
    outputs = Path("work/runs") / panel
    return list(map(str, engine_command(method, Path("bin"), source, outputs / "pdbqt" / key,
                                        outputs / "runs" / key / method, *bounds)))


def show(key, methods):
    from .leaderboard.corrections import corrected
    from .leaderboard.model import Leaderboard

    index = boxes()
    if key not in index:
        raise ValueError(f"Unknown case {key}. See datasets/boxes.csv for valid identifiers.")
    panel, bounds = index[key]
    board = corrected(Leaderboard())
    cohort, = (c for c in board.cohorts.values() if key in c.cases)
    print(f"{key}   {cohort.spec['title']}   {cohort.cases[key].site}")
    print(f"Box center {bounds[0]} Å   size {bounds[1]} Å")
    print("Commands use bin/ for installed programs and work/ for the staged files.")
    print("The CPU runner also applies CPU affinity, thread limits and a 300-second timeout.")
    for method in methods:
        outcome = board.outcomes[cohort.id, "CPU", LABELS[method]][key]
        elapsed = f"{outcome.seconds:.3f} s" if outcome.seconds is not None else "no individual time"
        result = "valid hit" if outcome.valid else ("within 2 Å, failed checks" if outcome.near else "miss")
        if outcome.failure:
            result += f" ({outcome.failure} failure)"
        rmsd = f"{outcome.rmsd:.3f} Å" if outcome.rmsd is not None else "no RMSD"
        print(f"\n{LABELS[method]}   {result}   {rmsd}   {elapsed}")
        if outcome.failed_checks:
            print("Failed or unavailable checks:", ", ".join(outcome.failed_checks))
        print(shlex.join(command(key, panel, bounds, method)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", help="Registered case identifier, e.g. 5SAK_ZRY")
    parser.add_argument("--methods", choices=METHODS, nargs="+", default=METHODS)
    args = parser.parse_args()
    try:
        show(args.case, args.methods)
    except ValueError as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()

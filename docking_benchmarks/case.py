"""Show the registered inputs, CPU commands and first-pose measurements for one case."""

import argparse
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
import shlex

from .companions import COORDS, PANELS as COMPANIONS, roster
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


def all_boxes(root=ROOT):
    data = boxes(root)
    for panel in COMPANIONS:
        for row in roster(panel, root / "datasets/companions"):
            key = row["target"]
            if key in data:
                raise ValueError(f"Repeated companion case {key}")
            values = [json.loads(row[col]) for col in COORDS]
            data[key] = panel, [values[:3], values[3:]]
    return data


def site_boxes(root=ROOT):
    from .sites import PANEL, roster as markers

    return {r["target"]: (PANEL, json.loads(r["bounds"])) for r in markers(root / "datasets")}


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


def show(key, methods, alternate=False):
    from .leaderboard.matched import published
    from .leaderboard.model import Leaderboard

    index = site_boxes() if alternate else all_boxes()
    if key not in index:
        if alternate:
            raise ValueError(f"{key} has no alternative Astex box. See datasets/original/astex-sites.csv.")
        raise ValueError(f"Unknown case {key}. See datasets/boxes.csv and datasets/companions/ for identifiers.")
    panel, bounds = index[key]
    board = published(Leaderboard())
    if alternate:
        board = board.sites
    display(board, panel, key, bounds, methods)


def display(board, panel, key, bounds, methods):
    """Describe the registered inputs and actual calls, including any skipped launch."""
    from .leaderboard.matched import BASE, PDBQT

    cohort, = (c for c in board.cohorts.values() if key in c.cases)
    entry, case = board.entries[key], cohort.cases[key]
    study = board.study[panel]
    attempts = {r["engine"]: r for r in study.rows if r["case"] == key}
    print(f"{key}   {cohort.spec['title']}   {case.site}")
    print(f"Receptor {entry['receptor']}   reference {entry['reference']}   group {case.group}")
    if entry["selection"] != "keep":
        alternative = entry["representative"] or "none"
        print(f"Included in full results. One-input selection: {entry['selection']}, retained ID {alternative}.")
    print(f"Box center {bounds[0]} Å   size {bounds[1]} Å")
    print(f"Records in {BASE}/{panel}.csv   logical CPU {attempts[methods[0]]['logical_cpu']}")
    if any(m in PDBQT for m in methods):
        conversion = study.conversion[key]
        prep = conversion["receptor_preparation"] if conversion["status"] == "0" else "failed"
        print(f"Shared PDBQT conversion   {prep}   {float(conversion['seconds']):.3f} s outside the call")
    print("Commands use bin/ for installed programs and work/ for staged files.")
    print("The runner pins one CPU thread per call and applies a 300-second timeout.")
    for method in sorted(methods, key=lambda m: int(attempts[m]["engine_order"])):
        row = attempts[method]
        outcome = board.outcomes[cohort.id, "CPU", LABELS[method]][key]
        elapsed = f"{outcome.seconds:.3f} s" if outcome.seconds is not None else "no launch"
        result = "valid hit" if outcome.valid else ("within 2 Å, failed checks" if outcome.near else "miss")
        if outcome.failure:
            result += f" ({outcome.failure} failure, {row['failure_detail']})"
        rmsd = f"{outcome.rmsd:.3f} Å" if outcome.rmsd is not None else "no RMSD"
        slot = int(row["engine_order"]) + 1
        print(f"\n{slot}. {LABELS[method]}   {result}   {rmsd}   {elapsed}   status {row['status']}")
        if outcome.failed_checks:
            print("Failed or unavailable checks:", ", ".join(outcome.failed_checks))
        if row["command_sha256"]:
            print(shlex.join(command(key, panel, bounds, method)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", help="Registered case identifier, e.g. 5SAK_ZRY")
    parser.add_argument("--methods", choices=METHODS, nargs="+", default=METHODS)
    parser.add_argument("--alternate-site", action="store_true", help="Show the largest-ligand Astex repeat")
    args = parser.parse_args()
    try:
        show(args.case, args.methods, args.alternate_site)
    except ValueError as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()

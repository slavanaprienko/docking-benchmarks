"""Compare a complete set of first-pose scores with the published case records."""

import argparse
from collections import defaultdict
from pathlib import Path

from .case import LABELS
from .cpu.launch import METHODS
from .evaluate import FIELDS, PANELS, frozen_rows
from .leaderboard.corrections import corrected
from .leaderboard.model import Leaderboard, normalize, read_rows
from .leaderboard.report import hit_fraction, table
from .run import SUITE


def read_scores(board, panel, path, methods):
    """Require every planned attempt once. Recompute the endpoint from the stored checks."""
    expected = {r["target"]: r for r in frozen_rows(panel)}
    index = {key: cid for cid, cohort in board.cohorts.items() for key in cohort.cases}
    seen = defaultdict(dict)
    source = {"id": path.name, "format": "cpu", "hardware_column": "cpu", "timing": "invocation"}
    for row in read_rows(path.parent, path.name):
        if not set(FIELDS).issubset(row):
            raise ValueError(f"Expected the evaluator CSV format in {path}")
        key, method = row["case"], row["engine"]
        if key not in expected or method not in methods or key in seen[method]:
            raise ValueError(f"Unexpected or duplicate attempt in {panel}: {key}/{method}")
        cohort = board.cohorts[index[key]]
        label = PANELS[panel]
        if panel == "posex-added":
            label += "-" + expected[key]["cohort"]
        if row["panel"] != label or row["site"] != cohort.cases[key].site or row["batch"] == "smoke":
            raise ValueError(f"Panel, site or batch mismatch for {key}/{method}")
        int(row["status"])
        seen[method][key] = normalize(row, source, cohort)
    for method in methods:
        missing = expected.keys() - seen[method].keys()
        if missing:
            raise ValueError(f"{panel}/{method} is missing {len(missing)} attempts, including {min(missing)}")
    return seen


def compare(board, directory, panels, methods):
    reference = {key: cid for cid, cohort in board.cohorts.items() for key in cohort.cases}
    for panel in panels:
        scores = read_scores(board, panel, directory / f"{panel}.csv", methods)
        for method in methods:
            baseline = LABELS.get(method, "GNINA default")
            counts = [0, 0, 0, 0]
            for key, result in scores[method].items():
                original = board.outcomes[reference[key], "CPU", baseline][key]
                counts[2 * int(result.valid) + int(original.valid)] += 1
            neither, lost, gained, both = counts
            total = sum(counts)
            yield [panel, LABELS.get(method, method), baseline, hit_fraction(gained + both, total),
                   hit_fraction(lost + both, total), str(gained), str(lost)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="Directory containing one PANEL.csv for each panel")
    parser.add_argument("--panels", choices=SUITE, nargs="+", default=SUITE)
    parser.add_argument("--method", help="Read one method per panel. External names are compared with GNINA default.")
    args = parser.parse_args()
    if len(set(args.panels)) != len(args.panels):
        parser.error("Each panel may be listed once")
    methods = [args.method] if args.method else METHODS
    try:
        rows = list(compare(corrected(Leaderboard()), args.directory, args.panels, methods))
    except (OSError, ValueError) as error:
        parser.error(str(error))
    print(table(["Panel", "Method", "Compared with", "Your run", "Published", "Your run only", "Published only"], rows))


if __name__ == "__main__":
    main()

"""Compare your first-pose scores with a published CPU configuration on the same cases."""

import argparse
from collections import Counter
from pathlib import Path

from .case import LABELS
from .companions import PANELS as COMPANIONS
from .cpu.launch import METHODS
from .leaderboard.model import Leaderboard, cluster_interval
from .leaderboard.panel import read_scores
from .leaderboard.report import hit_fraction, interval_text, table
from .run import SUITE
from .sites import PANEL as SITES


def paired_row(board, name, scores, method, against):
    reference = {key: cohort for cohort in board.cohorts.values() for key in cohort.cases}
    baseline = LABELS[against] if against else LABELS.get(method, "GNINA default")
    counts = [0, 0, 0, 0]
    sizes, delta = Counter(), Counter()
    for key, result in scores.items():
        cohort = reference[key]
        original = board.outcomes[cohort.id, "CPU", baseline][key]
        counts[2 * int(result.valid) + int(original.valid)] += 1
        group = cohort.cases[key].group
        sizes[group] += 1
        delta[group] += int(result.valid) - int(original.valid)
    _, lost, gained, both = counts
    total = sum(counts)
    interval = None
    if None not in sizes and len(sizes) >= 2:
        interval = cluster_interval(sizes, delta) if gained + lost else (0.0, 0.0, 0.0)
    change = interval_text(interval) if interval else f"{100 * (gained-lost) / total:+.1f} (ungrouped)"
    return [name, LABELS.get(method, method), baseline, hit_fraction(gained + both, total),
            hit_fraction(lost + both, total), change, str(gained), str(lost)]


def compare(board, directory, panels, methods, *, against=None, expanded=False, unique=False):
    combined = []
    if expanded:
        combined = [(p.removesuffix("-added"), p) for p in SUITE
                    if p.endswith("-added") and p in panels and p.removesuffix("-added") in panels]
        if not combined:
            raise ValueError("Provide both panel names for PoseX, Tide or Wierbowski to combine them")
    outcomes = {}
    for panel in panels:
        selected = board.sites if panel == SITES else board
        scores = read_scores(selected, panel, directory / f"{panel}.csv", methods, select=len(methods) == 1)
        if unique:
            if panel == SITES:
                raise ValueError("The alternative site experiment uses all 16 paired cases")
            scores = {method: {k: result for k, result in values.items() if k in board.keep}
                      for method, values in scores.items()}
        outcomes[panel] = scores
        for method in methods:
            yield paired_row(selected, panel, scores[method], method, against)
    for first, second in combined:
        for method in methods:
            a, b = outcomes[first][method], outcomes[second][method]
            if a.keys() & b.keys():
                raise ValueError(f"Duplicate case across panels for {first}")
            yield paired_row(board, first + " combined", {**a, **b}, method, against)


def main():
    from .leaderboard.matched import published

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="Directory containing one PANEL.csv for each panel")
    parser.add_argument("--panels", choices=(*SUITE, *COMPANIONS, SITES), nargs="+", default=SUITE)
    parser.add_argument("--method", help="Read one method per panel. External names default to GNINA default.")
    parser.add_argument("--against", choices=METHODS, help="Compare with a specific published CPU configuration")
    parser.add_argument("--expanded", action="store_true",
                        help="Also combine each available original and added pair within a dataset")
    parser.add_argument("--unique-inputs", action="store_true",
                        help="After checking the full roster, retain one active record per distinct input")
    args = parser.parse_args()
    if len(set(args.panels)) != len(args.panels):
        parser.error("Each panel may be listed once")
    methods = [args.method] if args.method else METHODS
    try:
        rows = list(compare(published(Leaderboard()), args.directory, args.panels, methods,
                            against=args.against, expanded=args.expanded, unique=args.unique_inputs))
    except (OSError, ValueError) as error:
        parser.error(str(error))
    if args.unique_inputs:
        print("One active record per distinct docking input. See datasets/metadata/entries.csv.\n")
    print(table(["Panel", "Method", "Baseline", "Method hits", "Baseline hits", "Δ, pp [95% CI]",
                 "Method only", "Baseline only"], rows))
    print("\nDifferences are percentage points. Intervals resample whole groups 10,000 times (seed 17). "
          "Ungrouped rows show only the difference.")


if __name__ == "__main__":
    main()

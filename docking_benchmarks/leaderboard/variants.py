"""Secondary analyses that preserve the original denominators and input choices."""

from collections import Counter
from statistics import mean

from ..case import LABELS
from ..cpu.audit import require
from ..cpu.launch import METHODS
from ..quality.report import TITLES
from ..run import SUITE
from .model import cluster_interval, read_rows
from .report import document, hit_fraction, interval_text, matched_times, percent, table


def paired_directions(board):
    reverse = {r["source"]: r["target"]
               for r in read_rows(board.root, "datasets/companions/astex-reverse/roster.csv")}
    original = board.cohorts["astex"].cases
    other = board.cohorts["astex-reverse"].cases
    require(len(reverse) == len(other) == 488 and all(original[k].group == other[v].group
                                                     for k, v in reverse.items()),
            "Changed pairing of the Astex structures")
    rows = []
    for method in METHODS:
        label = LABELS[method]
        first = board.outcomes["astex", "CPU", label]
        second = board.outcomes["astex-reverse", "CPU", label]
        transitions, counts, delta = Counter(), Counter(), Counter()
        for key, flipped in reverse.items():
            a, b = first[key].valid, second[flipped].valid
            transitions[a, b] += 1
            group = original[key].group
            counts[group] += 1
            delta[group] += int(b) - int(a)
        both = transitions[True, True]
        forward, backward = transitions[True, False], transitions[False, True]
        rows.append([label, hit_fraction(both + forward, len(reverse)), hit_fraction(both + backward, len(reverse)),
                     both, forward, backward, transitions[False, False], interval_text(cluster_interval(counts, delta))])
    return [
        "## What happens when a pair is reversed?",
        "For these 488 Astex pairs we have measurements in both directions. In one direction we dock ligand A "
        "into protein B. In the other we dock ligand B into protein A. This also changes the molecule that "
        "defines the pocket. The final column is reverse minus original recovery in percentage points. "
        "Resampling keeps the two directions and all cases for each of the 53 sites together.",
        table(["Method", "Original", "Reverse", "Both", "Original only", "Reverse only", "Neither",
               "Δ, pp [95% CI]"], rows),
    ]


def jointly(board, first, second, title):
    """Combine two source populations for a descriptive summary, keeping repeat structures together."""
    groups = {}
    for cid in (first, second):
        for key, case in board.cohorts[cid].cases.items():
            require(key not in groups, f"Repeated case {key} across study arms")
            groups[key] = case.group if first == "astex" else board.redocking_groups[key]
    counts = Counter(groups.values())
    require(None not in counts, "Incomplete group list")
    clocks = matched_times(board, [first, second])
    reference = board.registry["expanded_cpu"]["reference"]
    rows = []

    def outcomes(method):
        return {k: value for cid in (first, second) for k, value in board.outcomes[cid, "CPU", method].items()}

    baseline = outcomes(reference)
    for label in LABELS.values():
        values = outcomes(label)
        require(values.keys() == groups.keys(), f"Missing companion results for {label}")
        delta, hits = Counter(), Counter()
        for key, group in groups.items():
            hits[group] += int(values[key].valid)
            delta[group] += int(values[key].valid) - int(baseline[key].valid)
        interval = "Reference" if label == reference else interval_text(cluster_interval(counts, delta))
        rows.append((sum(hits.values()), [
            label, hit_fraction(sum(hits.values()), len(groups)),
            percent(mean(hits[k] / n for k, n in counts.items())),
            f"{mean(clocks[label]):.2f} s", interval,
        ]))
    values = [row for _, row in sorted(rows, key=lambda item: (-item[0], item[1][0]))]
    n = len(clocks[reference])
    return [f"### {title}",
            table(["Method", "Valid first pose", "Group mean", "Mean per call",
                   f"Δ vs {reference}, pp [95% CI]"], values),
            f"{len(groups):,} cases in {len(counts):,} groups. Timings use {n:,} cases with all five launches."]


def companion_analysis(board):
    return [
        *paired_directions(board),
        "## What if both sets of cases count?",
        "These two summaries show the effect of adding the companion panels. They mix different inputs "
        "or directions, so we also show each companion separately above. Neither changes the primary "
        "2,772-case leaderboard.",
        *jointly(board, "astex", "astex-reverse", "Astex in both directions"),
        "This includes all 1,112 original cases, including apo sites, plus the 488 reverse cases. "
        "The grouping key is the original query complex in both directions. The number of cases rises "
        "while the number of groups stays at 65.",
        *jointly(board, "posebusters", "redocking", "Redocking across two collections"),
        "Both collections use a 24 Å cube centered on the experimental ligand. They differ in their "
        "source structures and starting conformers. For this joint summary we group all 660 cases with "
        "the [same protein metadata](../datasets/metadata/README.md#protein-groups). Of 573 groups, "
        "38 span the two sources. The stand-alone PoseX-SD results retain their original 313 groups.",
    ]


def unique_inputs(board):
    sections = [
        "The [case index](../datasets/metadata/entries.csv) flags retired PDB identifiers and repeated "
        "inputs. We first exclude retired entries. We then keep the lexicographically first eligible "
        "case ID for each identical receptor, query start and box. Every method uses the same list. "
        "No reference pose or docking outcome enters the [selection](../datasets/metadata/README.md).",
        "The primary [leaderboard](OVERVIEW.md) retains every case. This check discards some distinct "
        "experimental observations as well as exact duplicates. It measures the effect of the counting rule.",
    ]
    groups = [("All main panels", SUITE)]
    groups.extend((TITLES[p], (p,)) for p in SUITE if any(r["panel"] == p and r["selection"] != "keep"
                                                        for r in board.entries.values()))
    for name, panels in groups:
        rows, common = [], set()
        for p in panels:
            common.update(k for k, r in board.study[p].conversion.items() if r["status"] == "0" and k in board.keep)
        for m in METHODS:
            full = [r for panel in panels for r in board.study[panel].rows if r["engine"] == m]
            active = [r for r in full if not board.entries[r["case"]]["obsolete"]]
            kept = [r for r in full if r["case"] in board.keep]
            times = [float(r["seconds"]) for r in kept if r["case"] in common]
            require(len(times) == len(common), f"Nonmatching timing sample for {name}/{m}")
            rates = [sum(int(row["valid_top1"]) for row in group) for group in (full, active, kept)]
            diff = 100 * (rates[2] / len(kept) - rates[0] / len(full))
            fractions = [hit_fraction(n, len(group)) for n, group in zip(rates, (full, active, kept), strict=True)]
            rows.append([LABELS[m], *fractions, f"{diff:+.2f}", f"{mean(times):.2f} s"])
        sections.extend([f"## {name}",
                         table(["Configuration", "All", "Without retired", "One per input", "Δ vs all, pp",
                                "Mean per call"], rows),
                         f"Mean time covers {len(common):,} retained cases with all five launches."])
    sections.extend(["## Reproduce the view",
                     "The other main panels and both companion studies have no exclusions. Across all ten "
                     "panels the rule retains 3,599 of 3,612 cases. The main denominator falls from 2,772 to 2,759.",
                     "After [scoring the main panels](../docs/suite.md), compare your results on the reduced "
                     "set. The command verifies each full roster before selecting rows.",
                     "```sh\npython3 -m docking_benchmarks.compare work/scores --unique-inputs --expanded\n```"])
    return document("One record per distinct docking input", sections)

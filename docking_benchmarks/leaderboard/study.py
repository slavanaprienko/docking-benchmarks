"""Timing, execution coverage, and paired comparisons on a single CPU host."""

from collections import Counter
from datetime import datetime
from math import ceil
from statistics import mean, median
import json

from ..case import LABELS
from ..companions import PANELS as COMPANIONS
from ..cpu.audit import require
from ..cpu.launch import METHODS
from ..protocol import FLAGS
from ..quality.report import TITLES
from ..run import SUITE
from ..sensitivity import sensitivity, sensitivity_table
from ..sites import PANEL as SITES
from .matched import BASE, PDBQT
from .report import (ENDPOINT, INTERVALS, document, expansion_order, expansion_parts,
                     hit_fraction, table, timed_rows)


def companion_results(board):
    sections = [
        "These two panels use the same CPU host, commands and scoring rules as the main study. "
        "Each changes the source population or the direction of the test. Neither contributes to "
        "the 2,772-case aggregate. [Selection and exclusions](../datasets/companions/README.md).",
        ENDPOINT, INTERVALS,
    ]
    for panel in COMPANIONS:
        cohort = board.cohorts[panel]
        sections.extend([f"## {cohort.spec['title']}", cohort.spec["description"], *timed_rows(board, [panel]),
                         f"[Case list](../datasets/companions/{panel}/roster.csv) · "
                         f"[All outcomes](matched/{panel}.csv)"])
    sections.append("The Astex reversal adds queries at existing sites. It does not add 488 independent "
                    "receptors. The redocking cases use a crystal-centered box. A high redocking rate "
                    "does not establish the same performance on cross-docking.")
    from .variants import companion_analysis
    sections.extend(companion_analysis(board))
    return document("Companion studies", sections)


def site_comparison(board):
    from ..quality.report import site_check

    alt = board.sites
    changed = alt.cohorts[SITES].cases
    counts = site_check(board.root)
    summaries, timings = [], []
    transitions = {key: [f"`{key}`"] for key in changed}
    for method in METHODS:
        label = LABELS[method]
        old = board.outcomes["astex", "CPU", label]
        new = alt.outcomes[SITES, "CPU", label]
        require(new.keys() == changed.keys(), f"Missing site alternative for {label}")
        hits = sum(r.valid for r in old.values())
        before = sum(old[k].valid for k in changed)
        after = sum(r.valid for r in new.values())
        better = sum(not old[k].valid and new[k].valid for k in changed)
        worse = sum(old[k].valid and not new[k].valid for k in changed)
        require(hits + better - worse == sum(r.valid for r in {**old, **new}.values()),
                f"Incorrect paired count for {label}")
        summaries.append([label, hit_fraction(hits, len(old)), hit_fraction(hits + better - worse, len(old)),
                          f"{before} → {after}", better, worse])
        timed = [k for k in changed if old[k].seconds is not None and new[k].seconds is not None]
        timings.append([label, len(timed), f"{mean(old[k].seconds for k in timed):.2f}",
                        f"{mean(new[k].seconds for k in timed):.2f}", sum(bool(old[k].failure) for k in changed),
                        sum(bool(r.failure) for r in new.values())])
        for key in changed:
            transitions[key].append(("Miss", "Gained", "Lost", "Hit")[2 * int(old[key].valid) + int(new[key].valid)])
    groups = {case.group for case in changed.values()}
    return document("Choosing the ligand that marks an Astex pocket", [
        "The primary rule uses the first numbered ligand in each occupied receptor. The alternative uses "
        "the largest by heavy-atom count. The [input audit](QUALITY.md) prompted this test. We registered "
        "the [16 changed boxes](../datasets/original/astex-sites.csv) before running them. "
        f"The changes affect {len(groups)} query groups. Under the alternative rule {counts['outside']} "
        "reference centroids lie outside the box, down from 13.",
        "## Valid first poses on all 1,112 cases",
        "Each column uses exactly the same case IDs. The 1,096 unchanged boxes use the same outcomes. "
        "For the remaining 16, both rules use the same query and receptor files. "
        "The primary leaderboard keeps the original site choices.",
        table(["Configuration", "First ligand", "Largest ligand", "Hits on the 16", "Gained", "Lost"], summaries),
        "## The 16 paired repeats",
        "Hit and miss mean the same result under both rules. Gained means only the largest ligand rule "
        "succeeded. Lost means only the first ligand rule succeeded. Every failure counts as a miss.",
        table(["Case", *[LABELS[m] for m in METHODS]], list(transitions.values())),
        "## Time per call on the changed cases",
        table(["Configuration", "Pairs timed", "First, s", "Largest, s", "First failures", "Largest failures"],
              timings),
        "Times are means over pairs with two launches. The 16 repeats ran after the main study with fewer "
        "concurrent cases. Host load and stochastic search can both affect these comparisons. "
        "One run per box does not separate either effect from the change in site.",
        "[Reproduce the test](../docs/sites.md) · [Primary results](matched/astex.csv) · "
        "[Repeat results](matched/astex-sites.csv) · [Alternative boxes](../datasets/original/astex-sites.csv)",
    ])


def repeated(previous, current):
    spec, original, added = expansion_parts(current)
    sections = [
        "Both runs use the same corrected case lists. Each row compares the same program on the same cases. "
        "The [archive](ARCHIVE.md) with [documented corrections](CORRECTIONS.md) supplies the earlier column. "
        "The repeat uses a single host and one script for every panel. Each gain and loss refers to a case "
        "whose valid first-pose decision changed.",
        "The difference includes search variability, hardware, timeouts and changes in how older predictions "
        "were read. To isolate scoring alone, see the [replay of saved predictions](REPLAY.md).",
    ]
    labels = [("All main panels", original + added), ("Original cases", original), ("Added cases", added)]
    labels.extend((current.cohorts[c].spec["title"], [c]) for c in original + added)
    for name, ids in labels:
        rows = []
        for method in expansion_order(current, spec, ids):
            a, b, gains, losses, present = 0, 0, 0, 0, 0
            for cid in ids:
                old = previous.outcomes[cid, "CPU", method]
                new = current.outcomes[cid, "CPU", method]
                require(old.keys() == new.keys(), f"Repeat roster changed for {cid}")
                for key, row in old.items():
                    earlier, later = row.valid, new[key].valid
                    present += 1
                    a += earlier
                    b += later
                    gains += later and not earlier
                    losses += earlier and not later
            rows.append([method, hit_fraction(a, present), hit_fraction(b, present), gains, losses,
                         f"{100 * (1 - (gains + losses) / present):.1f}%"])
        sections.extend([f"## {name}", table(["Method", "Earlier", "Repeat", "Gained", "Lost", "Agreement"], rows)])
    return document("How often did a repeat run change the result?", sections)


def runtime(board):
    """Cross-check recorded wall clocks. Each lane can run only one method at a time."""
    clocks = json.loads((board.root / BASE / "wall-clock.json").read_text())
    require(list(clocks) == ["main", *COMPANIONS, SITES], "Missing execution window")
    end, rows = None, []
    study = {**board.study, **board.sites.study}
    for name, clock in clocks.items():
        stamp, finish = (datetime.fromisoformat(clock[key]) for key in ("started_utc", "finished_utc"))
        require(stamp.utcoffset() == finish.utcoffset() and stamp.utcoffset().total_seconds() == 0
                and stamp < finish and (not end or stamp >= end), "Inconsistent run clocks")
        end = finish
        panels = SUITE if name == "main" else (name,)
        results = [row for p in panels for row in study[p].rows]
        conversions = [r for p in panels for r in study[p].conversion.values()]
        calls = [float(r["seconds"]) for r in results if r["seconds"]]
        elapsed = (finish - stamp).total_seconds()
        spent = sum(calls) + sum(float(r["seconds"]) for r in conversions)
        require(spent <= 32 * (elapsed + 1), "Durations exceed available lanes")
        occupied = Counter()
        for p in panels:
            for row in study[p].rows:
                lane = row["logical_cpu"]
                occupied[lane] += float(row["seconds"] or 0)
                if row["engine_order"] == "0":
                    occupied[lane] += float(study[p].conversion[row["case"]]["seconds"])
        require(max(occupied.values()) <= elapsed + 1, f"Durations exceed the run window for {name}")
        rows.append(["Eight main panels" if name == "main" else TITLES.get(name, "Astex site repeats"), f"{len(conversions):,}",
                     f"{len(results):,}", f"{len(calls):,}", f"{sum(calls) / 3600:.2f}",
                     f"{elapsed / 3600:.2f}", f"{3600 * len(conversions) / elapsed:.1f}"])
    return table(["Run", "Cases", "Planned", "Launched", "Sum of calls, h",
                  "Wall time, h", "Cases/h across all five"], rows)


def timing(board):
    sections = [
        "One AMD EPYC 9575F host ran 32 pinned logical CPUs on 16 physical cores. "
        "Each case occupied one lane for all five methods. The first program rotated by case. "
        "Each command requested one CPU thread and had a 300-second timeout.",
        "## Time for the study",
        runtime(board),
        "Wall time covers the complete docking command for each study, including shared conversion, "
        "process management and output. It excludes installation, dataset preparation, transfers and "
        "evaluation. [Astex site repeats](SITES.md) use 16 existing cases and count separately. The sum of calls adds elapsed times for individual programs running on parallel lanes. "
        "It is neither billed wall time nor processor time. [UTC windows](matched/wall-clock.json).",
        "## Per-call timings",
        "The mean and median use the same cases for every program within the row group. That set includes "
        "failed calls and timeouts. Its only exclusions are cases without a launch for all five methods. "
        "P95 is the nearest-rank 95th percentile. The last column includes measured PDBQT conversion if "
        "the method requires it. This gives the cost of running that program alone from the common files. "
        "The two PDBQT programs shared the conversion in the actual study.",
    ]
    groups = [("All main panels", SUITE), ("Original panels", [p for p in SUITE if not p.endswith("-added")]),
              ("Direct additions", [p for p in SUITE if p.endswith("-added")])]
    groups.extend((TITLES[p], (p,)) for p in board.study)
    for label, panels in groups:
        overhead = {key: float(r["seconds"]) for p in panels for key, r in board.study[p].conversion.items()
                    if r["status"] == "0"}
        duration = {m: [] for m in METHODS}
        for p in panels:
            for row in board.study[p].rows:
                if row["case"] in overhead:
                    duration[row["engine"]].append(float(row["seconds"]))
        rows = []
        for method in sorted(duration, key=lambda m: mean(duration[m])):
            times = sorted(duration[method])
            require(len(times) == len(overhead), f"Unmatched timing for {label}")
            full = mean(times) + (mean(overhead.values()) if method in PDBQT else 0)
            rows.append([LABELS[method], f"{len(times):,}", f"{mean(times):.2f}", f"{median(times):.2f}",
                         f"{times[ceil(.95 * len(times))-1]:.2f}", f"{full:.2f}"])
        sections.extend([f"### {label}", table(["Method", "Paired cases", "Mean s", "Median s", "P95 s",
                                               "Mean incl. conversion, s"], rows)])
    rows = []
    for panel, record in board.study.items():
        clocks = [float(item["seconds"]) for item in record.conversion.values()]
        complete = sum(r["status"] == "0" for r in record.conversion.values())
        rows.append([f"[{TITLES[panel]}](matched/conversion/{panel}.csv)", len(clocks), complete,
                     f"{mean(clocks):.2f}", f"{median(clocks):.2f}"])
    sections.extend(["## File conversion before launch",
                     "Each conversion ran once per case, outside the engine clock. Both successful and failed "
                     "conversions are included. GNINA and smina read the shared inputs directly.",
                     table(["Panel", "Conversions", "Succeeded", "Mean s", "Median s"], rows),
                     "The [historical timings](EARLIER_TIMING.md) span several processors. The "
                     "[GPU batch intervals](GPU.md) use a different clock."])
    return document("CPU runtime on the matched host", sections)


def failure_details(board):
    rows = []
    for label, panels in (("Main panels", SUITE), ("Companions", COMPANIONS)):
        for method in METHODS:
            counts = Counter(row["failure_detail"] for p in panels for row in board.study[p].rows
                             if row["engine"] == method)
            rows.append([label, LABELS[method], counts["conversion"], counts["timeout"],
                         counts["pdbqt_ring_type"], counts["other_atom_type"],
                         counts["nonzero_exit"] + counts["no_output"], counts["unscored"]])
    return ["## Why calls failed",
            table(["Study", "Method", "Conversion", "Timeout", "Ring atom type", "Other atom type",
                   "Other call error", "Scoring"], rows),
            "A conversion error prevented a launch. The atom-type columns count explicit parser errors "
            "in the program logs. Ring types are G or CG followed by a number. A rejected atom type can "
            "reflect a program’s input limitations even when the underlying structure is valid. Other "
            "call errors include empty output. [Case-level records](matched/README.md)."]


def physical_losses(board):
    """Partition the same attempts by outcome, then count overlapping failed checks."""
    sections = ["## Which first poses were close but failed physical checks?",
                "Within each row, the four outcome counts sum to the case count. A pose in the last "
                "two columns is within 2 Å. We count each of those poses once in the first table. "
                "A pose can fail several checks in the second. A check with no verdict also fails. "
                "These counts describe predictions and can reflect file interpretation as well as "
                "physical problems. They are not exclusion criteria."]
    for title, panels in (("Main study", SUITE), ("Companion studies", COMPANIONS)):
        summary, checks = [], []
        for method in METHODS:
            rows = [r for p in panels for r in board.study[p].rows if r["engine"] == method]
            close = [r for r in rows if r["within_2A"] == "1"]
            failed = Counter(f for r in close for f in FLAGS if r[f] != "1")
            checks.append(failed)
            missing = sum(not r["rmsd_angstrom"] for r in rows)
            valid = sum(r["valid_top1"] == "1" for r in close)
            losses = len(close) - valid
            require(losses == sum(any(r[f] != "1" for f in FLAGS) for r in close),
                    f"Physical checks disagree with valid hit count for {title}/{method}")
            summary.append([LABELS[method], len(rows), missing, len(rows) - missing - len(close), losses, valid])
        detail = [[f"`{f}`", *(counts[f] for counts in checks)] for f in FLAGS if any(c[f] for c in checks)]
        sections.extend([f"### {title}",
                         table(["Method", "Cases", "No RMSD", "Above 2 Å", "Close but invalid", "Valid hit"],
                               summary)])
        if detail:
            sections.extend(["Only checks with at least one failure among poses within 2 Å appear below.",
                             table(["Failed or unavailable check", *(LABELS[m] for m in METHODS)], detail)])
    return sections


def geometry(board):
    methods = {LABELS[m]: Counter() for m in METHODS}
    for panel in SUITE:
        for row in board.study[panel].rows:
            methods[LABELS[row["engine"]]].update(sensitivity(row))
    return document("Does the aromatic bond assignment change the result?", [
        "This sensitivity check uses the same first poses, protein alignments, reference choices and "
        "physical checks as the primary analysis. It repeats only the RMSD calculation after perceiving "
        "aromatic rings. The primary scores remain unchanged. [How it works](../docs/protocol.md#aromatic-bond-assignments).",
        "## Five CPU methods on the 2,772 main cases",
        sensitivity_table(methods),
        "## All configurations within each panel",
        sensitivity_table({TITLES[p]: r.geometry for p, r in board.study.items()}),
        "Paired means both calculations produced a number. Both hit columns refer to those pairs. "
        "No pose means no usable primary RMSD. No second RMSD means the audit calculation alone failed. "
        "RMSD changed counts differences greater than 0.0001 Å. The 2 Å column counts threshold crossings. "
        "Gained and lost count valid first-pose decisions. No calculation selects the lower of the two "
        "values for a case. [Historical file replay](REPLAY.md).",
    ])

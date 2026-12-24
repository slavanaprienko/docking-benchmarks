"""Summarize the same-environment replay of saved first poses and failed attempts."""

import argparse
from collections import Counter, defaultdict
import csv
from pathlib import Path

from .cpu.audit import require, valid_sha
from .evaluate import AUDIT_FIELDS, PANELS
from .sensitivity import sensitivity, sensitivity_table
from .leaderboard.model import ROOT, bit, number, physical_flags, read_rows
from .protocol import FLAGS, classify
from .run import SUITE, digest

PATH = "results/records/replay.csv"
COLUMNS = ("case", "engine", "status", "evaluation_error", "rmsd_angstrom", "within_2A",
           "valid_top1", *FLAGS, "sdf_sha256", *AUDIT_FIELDS)


def baseline(root):
    registered = {}
    for name in ("cpu-original", "posex-added", "tide-added", "wierbowski-added"):
        for row in read_rows(root, f"results/records/{name}.csv"):
            pair = row["case"], row["engine"]
            require(pair not in registered, f"Repeated archive entry {pair}")
            registered[pair] = row
    for row in read_rows(root, "results/records/posex-hydrogens.csv"):
        pair = row["case"], row["engine"]
        require(pair in registered, f"Unregistered reader correction {pair}")
        registered[pair] = row
    for row in read_rows(root, "results/records/posex-independent.csv"):
        pair = row["case"], row["engine"].replace(" ", "_")
        require(pair not in registered, f"Duplicate SDF archive entry {pair}")
        registered[pair] = row
    return registered


def decision(row):
    rmsd = number(row["rmsd_angstrom"])
    failed = bool(row.get("failure") or row.get("evaluation_error") or int(row.get("status", 0)))
    near, valid = classify(rmsd, physical_flags(row))
    if "valid_top1" in row:
        require((bit(row["within_2A"]), bit(row["valid_top1"])) == (near, valid), "Invalid success flags")
    require(failed == (rmsd is None), "A successful evaluation needs a finite RMSD")
    return near, valid, failed


def pack(directory, predictions, output):
    # One evaluator file per panel, plus one per archived SDF workflow.
    previous = baseline(ROOT)
    inputs = {engine for (_, engine), row in previous.items() if "backend" in row}
    rows = []
    for name in (*SUITE, *sorted(inputs)):
        for row in read_rows(directory, f"{name}.csv"):
            key, engine = pair = row["case"], row["engine"]
            require(pair in previous, f"Unexpected or duplicate case {pair}")
            old = previous.pop(pair)
            require((name in inputs) == ("backend" in old), f"Wrong source for {pair}")
            decision(row)
            record = {field: row[field] for field in COLUMNS if field in row}
            if name in inputs:
                require(name == engine and row["panel"] == PANELS["posex"], f"SDF name mismatch for {pair}")
                sensitivity(record)
                source = predictions / engine / (key + ".sdf")
                require(source.is_file() == (not old["failure"]), f"Missing or unexpected SDF for {pair}")
                record["sdf_sha256"] = digest(source) if source.is_file() else ""
            else:
                expected = PANELS[name]
                if name == "posex-added":
                    expected += "-" + old["panel"].rsplit("-", 1)[-1]
                require(row["panel"] == expected == old["panel"] and row["site"] == old["site"],
                        f"Wrong panel or site for {pair}")
            rows.append(record)
    require(not previous, f"Missing {len(previous)} archive measurements")
    with output.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(sorted(rows, key=lambda r: (r["case"], r["engine"])))


def compare(root):
    previous = baseline(root)
    counts, changed = defaultdict(Counter), []
    for row in read_rows(root, PATH):
        key, method = pair = row["case"], row["engine"]
        require(pair in previous, f"Repeated or unregistered replay outcome {pair}")
        old = previous.pop(pair)
        if "backend" in old:
            name = old["backend"] + " · " + old["engine"]
            counts[name].update(sensitivity(row))
            expected_status = "1" if old["failure"] else "0"
            require(row["status"] == expected_status, f"Unexpected SDF status for {pair}")
            require((not row["sdf_sha256"]) if old["failure"] else valid_sha(row["sdf_sha256"]),
                    f"Inconsistent saved file for {pair}")
        else:
            name = old["panel"]
            require(row["status"] == old["status"], f"CPU status changed at {pair}")
            require(not any(row[k] for k in AUDIT_FIELDS), f"Unexpected secondary fields for {pair}")
            require(not row["sdf_sha256"], "Unexpected SDF identifier on a run receipt")
        before, after = decision(old), decision(row)
        count = counts[name]
        count["n"] += 1
        count["failed"] += after[2]
        count["original"] += before[1]
        count["replay"] += after[1]
        count["gained"] += after[1] and not before[1]
        count["lost"] += before[1] and not after[1]
        count["near"] += before[0] != after[0]
        require(before[2] == after[2], f"Replay failure status changed at {pair}")
        if not before[2]:
            diff = [flag for flag in FLAGS if old[flag] != row[flag]]
            count["checks"] += bool(diff)
            count["rmsd"] += abs(float(row["rmsd_angstrom"]) - float(old["rmsd_angstrom"])) > .0001
            if diff or before != after:
                changed.append((name, key, method, old, row, before, after, diff))
    require(not previous, f"Incomplete archive replay: {len(previous)} missing attempts")
    for name, count in counts.items():
        require(count["replay"] - count["original"] == count["gained"] - count["lost"],
                f"Unbalanced replay comparison for {name}")
    return counts, changed


def repaired_cases(root):
    """Check the same coordinates again for the separate, four-input repair experiment."""
    from .leaderboard.report import table

    def index(path):
        values = {}
        for row in read_rows(root, path):
            pair = row["case"], row["engine"]
            require(pair not in values, f"Repeated repair replay at {pair}")
            decision(row)
            values[pair] = row
        return values

    earlier = index("results/records/repaired-inputs.csv")
    replay = index("results/records/repair-replay.csv")
    require(earlier.keys() == replay.keys() and len(replay) == 20, "Incomplete repair replay")
    by_case = defaultdict(Counter)
    for (case, method), old in earlier.items():
        now = replay[case, method]
        require(all(old[name] == now[name] for name in ("panel", "site", "batch", "cpu", "status", "seconds")),
                f"Run identity changed for {case}/{method}")
        a, b = decision(old), decision(now)
        require(a[2] == b[2], f"Unexpected scoring failure for {case}/{method}")
        c = by_case[case]
        c["n"] += 1
        c["previous"] += a[1]
        c["current"] += b[1]
        c["changed"] += a[1] != b[1]
        c["checks"] += any(old[flag] != now[flag] for flag in FLAGS)
    return table(["Repaired input", "Attempts", "Previous hits", "Replay hits", "Changed decisions", "Changed checks"],
                 [[case, *[c[k] for k in ("n", "previous", "current", "changed", "checks")]]
                  for case, c in sorted(by_case.items())])


def report(root):
    from .leaderboard.report import document, table

    counts, changed = compare(root)

    def section(sdf):
        rows = []
        for name, c in sorted(counts.items()):
            if (" · " in name) != sdf:
                continue
            rows.append([name, *[f"{c[k]:,}" for k in
                          ("n", "failed", "original", "replay", "gained", "lost", "near", "checks")]])
        return table(["Input", "Attempts", "Failed", "Previous hits", "Replay hits", "Gained", "Lost",
                      "2 Å flips", "Checks changed"], rows)

    changes = []
    for name, key, method, old, new, a, b, diff in changed:
        label = name if " · " in name else name + " · " + method
        endpoint = ("hit" if a[1] else "miss") + " → " + ("hit" if b[1] else "miss")
        checks = ", ".join(diff) if diff else "same"
        changes.append([label, key, f"{float(old['rmsd_angstrom']):.4f}",
                        f"{float(new['rmsd_angstrom']):.4f}", endpoint, checks])
    total = sum(counts.values(), Counter())
    return document("Scoring the archived predictions again", [
        f"The scorer revisited {total['n']:,} attempts. It counted {total['gained']} new hits and "
        f"{total['lost']} lost hits. Each change is a different judgment of a saved pose. "
        "No docking program was rerun for this comparison.",
        "The columns labeled gained and lost count joint success changes. The 2 Å column counts geometric "
        "threshold crossings. The last column counts poses for which at least one of the 20 checks changed. "
        "A pose can appear in several columns. A failure has no usable RMSD.",
        "## Archived CPU runs", section(False),
        "These records come from the earlier run receipts. They include the failed attempts on four inputs "
        "that were [repaired separately](CORRECTIONS.md). The 18 PoseX reader fixes apply to both columns. "
        "On the original PoseX panel the run receipts cover the two GNINA CPU settings. The other three "
        "controls have saved SDF files below.",
        "## Original PoseX SDF files", section(True),
        "The historical calculation used the saved SDF atom order. The common reader transfers the same heavy-atom "
        "coordinates onto the starting query graph before alignment. Alternate assignments of single and double "
        "bonds can affect which ring symmetries the PoseBusters loader recognizes. Energy checks can also vary "
        "between environments. The [aromaticity audit](../docs/protocol.md#aromatic-bond-assignments) measures "
        "sensitivity separately.",
        "## Aromaticity check on the saved PoseX files",
        "The table compares two RMSD calculations on the same predicted coordinates. The physical checks are "
        "held fixed. Both hit counts use only pairs with both measurements. A change in RMSD here means "
        "more than 0.0001 Å. This check does not replace the registered result.",
        sensitivity_table({k: c for k, c in sorted(counts.items()) if " · " in k}),
        "## Repaired inputs",
        "A separate check covers the four repaired inputs. The 20 [replayed records](records/repair-replay.csv) "
        "use the predictions from the [repair runs](records/repaired-inputs.csv). These are repeat cases "
        "outside the 16,638 attempts above.",
        repaired_cases(root),
        "## Every changed decision or check in the initial replay",
        f"RMSD differed by more than 0.0001 Å on {total['rmsd']:,} poses. This table lists only cases where "
        "the geometric decision, the joint decision or one of the physical checks changed.",
        table(["Input", "Case", "Previous Å", "Replay Å", "Valid top 1", "Changed checks"], changes),
        "[Case records](records/replay.csv) · [Earlier CPU records](records/cpu-original.csv) · "
        "[Earlier SDF records](records/posex-independent.csv) · [Reproduction notes](../docs/replay.md)"
    ])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scores", type=Path, help="One panel or method CSV per replay job")
    parser.add_argument("--predictions", required=True, type=Path, help="Historical METHOD/CASE.sdf directories")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    pack(args.scores, args.predictions, args.output)


if __name__ == "__main__":
    main()

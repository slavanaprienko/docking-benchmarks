"""Check a second RMSD calculation while holding coordinates and physical checks fixed."""

from .cpu.audit import require
from .leaderboard.model import bit, number, physical_flags
from .protocol import classify


def sensitivity(row):
    """Return contributions to a paired comparison. Never substitute an alternative pose."""
    primary = number(row["rmsd_angstrom"])
    alternative = number(row["aromatic_rmsd_angstrom"])
    fields = row["aromatic_valid_top1"], row["aromatic_error"]
    if primary is None:
        require(alternative is None and fields == ("", ""), "Unexpected audit result for a missing pose")
        return {"missing": 1}
    if alternative is None:
        require(fields == ("", "unavailable"), "An unscorable audit needs an explicit failure")
        return {"unavailable": 1}
    flags = physical_flags(row)
    before, after = classify(primary, flags), classify(alternative, flags)
    require(not fields[1] and bit(fields[0]) == after[1], "Inconsistent alternative success flag")
    return {
        "paired": 1,
        "standard": int(before[1]),
        "aromatic": int(after[1]),
        "aromatic_gained": int(after[1] and not before[1]),
        "aromatic_lost": int(before[1] and not after[1]),
        "threshold": int(before[0] != after[0]),
        "different": int(abs(primary - alternative) > 0.0001),
    }


def sensitivity_table(counts):
    from .leaderboard.report import table

    for name, count in counts.items():
        require(count["aromatic"] - count["standard"] == count["aromatic_gained"] - count["aromatic_lost"],
                f"Unbalanced aromaticity comparison for {name}")
    rows = [[name, *[f"{c[field]:,}" for field in
             ("paired", "missing", "unavailable", "different", "threshold", "standard", "aromatic", "aromatic_gained", "aromatic_lost")]]
            for name, c in counts.items()]
    return table(["Input", "Paired", "No pose", "No second RMSD", "RMSD changed", "2 Å flips",
                  "Standard hits", "Aromatic hits", "Gained", "Lost"], rows)

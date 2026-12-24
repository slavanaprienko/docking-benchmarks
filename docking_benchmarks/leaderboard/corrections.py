"""Apply the published input and reader fixes to an independent copy of the evidence."""

from copy import copy

from docking_benchmarks.repair import ASTEX, WIERBOWSKI
from .model import normalize, read_rows

STEREO_CASES = ("7WA2_BEN", "7XVU_BCZ", "7XVU_ZMR", "7XVV_BCZ", "7XVW_ZMR", "9BOM_RKX")
SDF_METHODS = ("ensemble", "gnina", "smina")
REPAIRS = "results/records/repaired-inputs.csv"
READER = "results/records/posex-hydrogens.csv"


def corrected(frozen):
    """Replace precisely the failed attempts, without looking at the new hit status."""
    board = copy(frozen)
    board.outcomes = {key: dict(rows) for key, rows in frozen.outcomes.items()}
    names = next(s["engine_map"] for s in board.registry["sources"] if s["path"].endswith("/cpu-original.csv"))
    expected = {
        REPAIRS: {(key, method): ("Astex", "astex", "docking") if key in ASTEX
                  else ("Wierbowski-extension", "wierbowski-extension", "preparation")
                  for key in (*ASTEX, WIERBOWSKI) for method in names},
        READER: {(key, method): ("PoseX-extension-nonhuman", "posex-extension-nonhuman", "evaluation")
                 for key in STEREO_CASES for method in SDF_METHODS},
    }
    for path, pending in expected.items():
        for row in read_rows(board.root, path):
            key, method = row["case"], row["engine"]
            if (key, method) not in pending:
                raise ValueError(f"Unregistered or duplicate correction for {key}/{method}")
            panel, cid, failure = pending.pop((key, method))
            cohort = board.cohorts[cid]
            if (row["panel"], row["site"], row["batch"]) != (panel, cohort.cases[key].site, "corrected"):
                raise ValueError(f"Wrong case provenance for {key}/{method}")
            cases = board.outcomes[cid, "CPU", names[method]]
            old = cases[key]
            if old.failure != failure or old.valid or old.near:
                raise ValueError(f"Correction does not match a recorded {failure} failure for {key}/{method}")
            source = {"format": "cpu", "id": path, "hardware_column": "cpu",
                      "timing": old.timing if path == READER else "repair-invocation"}
            new = normalize(row, source, cohort)
            if path == READER and (new.seconds, new.hardware) != (old.seconds, old.hardware):
                raise ValueError(f"Reader correction changed execution data for {key}/{method}")
            if path == REPAIRS and (not new.hardware or new.seconds is None):
                raise ValueError(f"Missing rerun timing for {key}/{method}")
            cases[key] = new
        if pending:
            raise ValueError(f"Missing corrections in {path}: {sorted(pending)}")
    return board

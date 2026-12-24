"""Read a complete, registered score table, including failed attempts."""

from collections import defaultdict

from ..evaluate import FIELDS, PANELS, frozen_rows
from .model import normalize, read_rows


def read_scores(board, panel, path, methods, *, rows=None, select=False):
    """Require every planned attempt once. Recompute the endpoint from the stored checks."""
    expected = {r["target"]: r for r in frozen_rows(panel, board.root / "datasets")}
    index = {key: cid for cid, cohort in board.cohorts.items() for key in cohort.cases}
    seen = defaultdict(dict)
    source = {"id": path.name, "format": "cpu", "hardware_column": "cpu", "timing": "invocation"}
    if rows is None:
        rows = read_rows(path.parent, path.name)
    for row in rows:
        if not set(FIELDS).issubset(row):
            raise ValueError(f"Expected the evaluator CSV format in {path}")
        key, method = row["case"], row["engine"]
        if select and method not in methods:
            continue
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

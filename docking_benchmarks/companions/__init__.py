"""Supplementary panels with different source populations than the main study."""

import csv
from pathlib import Path

DATA = Path(__file__).resolve().parents[2] / "datasets/companions"
PANELS = {"astex-reverse": "Astex-reciprocal", "redocking": "PoseX-SD-companion"}
SITES = {"astex-reverse": "occupied", "redocking": "crystal-centered"}
FILES = ("protein.pdb", "query.sdf", "box.json")
COORDS = tuple(f"{kind}_{axis}" for kind in ("center", "size") for axis in "xyz")


def roster(panel, root=DATA):
    if panel not in PANELS:
        raise ValueError(f"Unknown companion panel {panel}")
    with (root / panel / "roster.csv").open() as stream:
        return list(csv.DictReader(stream))

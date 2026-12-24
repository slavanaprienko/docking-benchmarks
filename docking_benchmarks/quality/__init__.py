"""Dataset diagnostics. No engine result is used to select or exclude a case."""

from ..companions import PANELS as COMPANIONS
from ..run import SUITE

PANELS = (*SUITE, *COMPANIONS)
COLUMNS = ("panel", "case", "references", "placed", "connectivity", "same_distances",
           "same_coordinates", "centroid_gap_angstrom")

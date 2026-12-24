"""Independent site geometry for a single prepared SDF molecule."""

from pathlib import Path

import numpy as np
from rdkit import Chem


def site_coordinates(path):
    """Read occupied heavy-atom coordinates from one 3D SDF molecule."""
    with Path(path).open("rb") as stream:
        molecules = iter(Chem.ForwardSDMolSupplier(stream, sanitize=False, removeHs=False))
        mol = next(molecules, None)
        end = object()
        if next(molecules, end) is not end:
            raise ValueError("The site SDF must contain a single molecule")
    if mol is None or mol.GetNumConformers() != 1 or not mol.GetConformer().Is3D():
        raise ValueError("The site file must contain a readable molecule with 3D coordinates")
    positions = mol.GetConformer().GetPositions()
    points = np.asarray([positions[atom.GetIdx()] for atom in mol.GetAtoms() if atom.GetAtomicNum() > 1], dtype=float)
    if points.ndim != 2 or points.shape[1] != 3 or not len(points) or not np.isfinite(points).all():
        raise ValueError("The site needs nonempty finite 3D coordinates")
    return points


def site_box(path):
    """Return the frozen box protocol in receptor coordinates."""
    points = site_coordinates(path)
    low, high = points.min(axis=0), points.max(axis=0)
    return ((low + high) / 2).tolist(), np.maximum(20, high - low + 8).tolist()

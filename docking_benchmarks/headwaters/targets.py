"""Optional standalone RDKit adapter for supervised pose training.

Only the training archive contains labels. No fitted weights or evaluation files
are needed. Coordinates are in the supplied receptor's frame, in angstroms.
"""

from dataclasses import dataclass
from io import BytesIO
import json
import math


@dataclass(frozen=True)
class Target:
    case: str
    task: str
    group: str
    weight: float
    receptor: bytes
    center: tuple
    size: tuple
    query: bytes
    heavy_indices: tuple
    coordinates: tuple


def molecule(raw):
    """Keep original heavy atom indices, including starts with interleaved hydrogens."""
    from rdkit import Chem

    molecules = list(Chem.ForwardSDMolSupplier(BytesIO(raw), removeHs=False))
    if len(molecules) != 1 or molecules[0] is None:
        raise ValueError("Expected exactly one readable molecule")
    mol = molecules[0]
    indices = tuple(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    stripped = Chem.RemoveAllHs(mol)
    if not indices or stripped.GetNumAtoms() != len(indices) or stripped.GetNumConformers() != 1:
        raise ValueError("Invalid heavy atom graph")
    if not all(math.isfinite(v) for row in stripped.GetConformer().GetPositions() for v in row):
        raise ValueError("Invalid coordinates")
    return stripped, indices


def map_coordinates(query, truth):
    """Map by graph and stereo only. One valid correspondence need not be unique."""
    from rdkit import Chem

    q, indices = molecule(query)
    t, _ = molecule(truth)
    if Chem.MolToSmiles(q) != Chem.MolToSmiles(t):
        raise ValueError("Different ligand graphs or stereochemistry")
    match = t.GetSubstructMatch(q, useChirality=True)
    if sorted(match) != list(range(t.GetNumAtoms())) or len(match) != len(indices):
        raise ValueError("No exact heavy atom correspondence")
    coords = tuple(tuple(t.GetConformer().GetAtomPosition(j)) for j in match)
    return indices, coords


def example(data, case):
    """Return one labeled target in the heavy atom order of the query SDF."""
    if data.role != "train" or data.kind != "training":
        raise ValueError("Only training examples have supervised targets")
    row = data.rows[case]
    center, size = json.loads(data.read(case, "box.json"))
    query = data.read(case, "query.sdf")
    ids, coords = map_coordinates(query, data.read(case, "truth.sdf"))
    return Target(
        case,
        row["task"],
        row["group"],
        row["weight"],
        data.read(case, "protein.pdb"),
        tuple(center),
        tuple(size),
        query,
        ids,
        coords,
    )

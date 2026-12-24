"""The shared first-pose endpoint. No molecular packages are needed for tabulation."""

import math

FLAGS = (
    "mol_pred_loaded", "mol_true_loaded", "mol_cond_loaded", "sanitization",
    "molecular_formula", "molecular_bonds", "tetrahedral_chirality",
    "double_bond_stereochemistry", "bond_lengths", "bond_angles",
    "internal_steric_clash", "aromatic_ring_flatness", "double_bond_flatness",
    "internal_energy", "minimum_distance_to_protein",
    "minimum_distance_to_organic_cofactors", "minimum_distance_to_inorganic_cofactors",
    "volume_overlap_with_protein", "volume_overlap_with_organic_cofactors",
    "volume_overlap_with_inorganic_cofactors",
)


def classify(rmsd, checks):
    """Missing checks can never pass, even for a geometric hit."""
    near = rmsd is not None and math.isfinite(rmsd) and 0 <= rmsd <= 2.0
    return near, near and all(checks.get(name) is True for name in FLAGS)

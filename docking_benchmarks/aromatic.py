"""Sensitivity of the geometric endpoint to alternate Kekulé bond assignments."""

import math


def aromatic_copy(molecule):
    """Perceive aromatic rings on a copy, preserving coordinates and atom identities."""
    from rdkit import Chem

    if molecule is None or not molecule.GetNumConformers():
        raise ValueError("Missing ligand coordinates")
    work = Chem.Mol(molecule)
    work.UpdatePropertyCache(strict=False)
    flags = Chem.SanitizeFlags
    Chem.SanitizeMol(work, sanitizeOps=flags.SANITIZE_SYMMRINGS | flags.SANITIZE_SETAROMATICITY)
    return work


def aromatic_rmsd(prediction, reference):
    """Keep the registered PoseBusters loader, correspondence and reference selection."""
    from posebusters.modules.rmsd import check_rmsd
    from posebusters.tools.loading import safe_load_mol, safe_supply_mols

    params = dict(cleanup=False, sanitize=False, add_hs=False, assign_stereo=False, load_all=True)
    first = next(iter(safe_supply_mols(prediction, indices=[0], **params)))
    true = safe_load_mol(path=reference, **params)
    result = check_rmsd(aromatic_copy(first), aromatic_copy(true))
    value = float(result["results"]["rmsd"])
    if not math.isfinite(value) or value < 0:
        raise ValueError("No finite alternative RMSD")
    return value

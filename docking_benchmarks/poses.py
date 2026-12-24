"""Read the first reported pose and put it in the evaluation frame."""

import hashlib
import json
import math
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory

from docking_benchmarks.cpu.pdbqt import predicted_molecule
from docking_benchmarks.protocol import FLAGS, classify

CONFIG_SHA256 = "72e8ae64aab94a3d3c3ac533aca0fe93840e9837c22a599c9490b332c637c998"


def posex_query_graph(query_path, predicted_path, *, corrected=False):
    """Original PoseX classic-control mapping: atomic numbers and connectivity."""
    from rdkit import Chem

    def graph(molecule):
        builder = Chem.RWMol()
        for atom in molecule.GetAtoms():
            builder.AddAtom(Chem.Atom(atom.GetAtomicNum()))
        for bond in molecule.GetBonds():
            builder.AddBond(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx(), Chem.BondType.SINGLE)
        return builder.GetMol()

    query = Chem.SDMolSupplier(str(query_path))[0]
    prediction = Chem.SDMolSupplier(str(predicted_path), sanitize=False, removeHs=False)[0]
    if query is None or prediction is None:
        raise ValueError("Unreadable PoseX query or first prediction")
    # RDKit normally keeps explicit H atoms that encode double-bond stereo.
    # The PoseX map compares only the heavy atoms, then restores query bonds.
    prediction = Chem.RemoveHs(prediction, sanitize=False)
    if corrected and prediction.GetNumAtoms() > query.GetNumAtoms():
        # Only discard ordinary stereo-defining hydrogens left by the first pass.
        # An extra heavy atom, isotope or changed connectivity must still fail.
        options = Chem.RemoveHsParameters()
        options.removeDefiningBondStereo = True
        prediction = Chem.RemoveHs(prediction, options, sanitize=False)
    if prediction.GetNumAtoms() != query.GetNumAtoms() or prediction.GetNumBonds() != query.GetNumBonds():
        raise ValueError("PoseX prediction and query graph sizes differ")
    match = graph(prediction).GetSubstructMatch(graph(query))
    if len(match) != query.GetNumAtoms():
        raise ValueError("PoseX prediction cannot be mapped to the query graph")
    for i, j in enumerate(match):
        query.GetConformer().SetAtomPosition(i, prediction.GetConformer().GetAtomPosition(j))
    return query


def first_pose(source, path, *, pdbqt=None, posex=False, corrected=False):
    """Read exactly the first model. A malformed first output ends the attempt."""
    from rdkit import Chem

    query = source / "query.sdf"
    if path.suffix == ".pdbqt":
        if pdbqt is None:
            raise ValueError("PDBQT predictions need the original atom map")
        return predicted_molecule(query, pdbqt, path)
    if posex:
        return posex_query_graph(query, path, corrected=corrected)
    mol = Chem.SDMolSupplier(str(path))[0]
    if mol is None:
        raise ValueError("Unreadable first SDF pose")
    return mol


def make_evaluator():
    from posebusters import PoseBusters
    from rdkit import rdBase

    expected = {"posebusters": "0.4.4", "numpy": "1.26.4", "pandas": "2.2.3"}
    actual = {package: version(package) for package in expected}
    if actual != expected or rdBase.rdkitVersion != "2024.09.1":
        raise ValueError(f"Expected {expected} and RDKit 2024.09.1, found {actual} and {rdBase.rdkitVersion}")
    evaluator = PoseBusters(config="redock", top_n=None, max_workers=0)
    evaluator.config["loading"]["mol_true"]["load_all"] = True
    config = json.dumps(evaluator.config, sort_keys=True, allow_nan=False, ensure_ascii=True, separators=(",", ":"))
    if hashlib.sha256((config + "\n").encode()).hexdigest() != CONFIG_SHA256:
        raise ValueError("PoseBusters configuration differs from the frozen protocol")
    return evaluator


def posex_frame(source, molecule, directory, context):
    """Apply the protein alignment after the engine has committed to one pose."""
    from rdkit import Chem
    from docking_benchmarks.independent.alignment import align, load_ref

    cmd, archive, candidates = context
    members = candidates[source.name]["members"]
    files = load_ref(archive, {"members": {
        "reference_protein": members["reference_protein"],
        "ligands": members["references"],
        "protein": members["protein"],
    }}, directory)
    if files["protein"].read_bytes() != (source / "protein.pdb").read_bytes():
        raise ValueError("Receptor differs from the PoseX source archive")
    files["predicted"] = directory / "predicted.sdf"
    Chem.MolToMolFile(molecule, str(files["predicted"]))
    align(cmd, files, directory)
    return directory / "predicted_aligned.sdf", files["ligands"], directory / "protein_aligned.pdb"


def score_pose(evaluator, source, prediction, truth, *, pdbqt=None, posex=None, corrected=False,
               audit_aromaticity=False):
    """One physical and geometric test for all engines, after panel-specific alignment."""
    import numpy as np
    import pandas as pd
    from rdkit import Chem

    molecule = first_pose(source, prediction, pdbqt=pdbqt, posex=posex is not None, corrected=corrected)
    with TemporaryDirectory() as tmp:
        directory = Path(tmp)
        if posex is not None:
            pred, truth, protein = posex_frame(source, molecule, directory, posex)
        else:
            pred, protein = directory / "prediction.sdf", source / "protein.pdb"
            molecule.SetProp("_Name", "")
            Chem.MolToMolFile(molecule, str(pred))
        record = {"mol_pred": str(pred), "mol_true": str(truth), "mol_cond": str(protein)}
        result = evaluator.bust_table(pd.DataFrame([record]), full_report=True)
        if len(result) != 1:
            raise ValueError("Expected one first-pose evaluation")
        row = result.iloc[0]
        flags = {}
        for name in FLAGS:
            value = row[name]
            if pd.isna(value):
                flags[name] = False
            elif isinstance(value, (bool, np.bool_)) or value in (0, 1):
                flags[name] = bool(value)
            else:
                raise ValueError(f"Non-binary physical check {name}")
        rmsd = float(row.rmsd) if pd.notna(row.rmsd) and math.isfinite(float(row.rmsd)) else None
        near, valid = classify(rmsd, flags)
        score = {"rmsd": rmsd, "geometry": near, "joint": valid, "flags": flags}
        if audit_aromaticity and rmsd is not None:
            from .aromatic import aromatic_rmsd
            try:
                alternative = aromatic_rmsd(pred, truth)
            except (ValueError, RuntimeError, StopIteration, AssertionError, TypeError):
                # Keep the primary result even when the secondary alignment cannot be measured.
                score["aromatic_error"] = "unavailable"
            else:
                score["aromatic_rmsd_angstrom"] = alternative
                score["aromatic_valid_top1"] = int(classify(alternative, flags)[1])
        return score

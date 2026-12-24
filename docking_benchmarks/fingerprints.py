"""Validate the prepared molecular inputs before they reach any docking program."""

import csv
import hashlib
import json
from pathlib import Path

from .companions import PANELS as COMPANIONS, roster as companion_roster
from .run import INPUTS, digest

DATA = Path(__file__).resolve().parents[1] / "datasets"
ORIGINAL = DATA / "original"
ENGINE_FILES = ("protein.pdb", "query.sdf", "box.json")


def hashes(panel, *, data=DATA):
    if panel == "astex-sites":
        from .sites import roster
        base = {**hashes("astex", data=data), **hashes("repairs", data=data)}
        values = {}
        for row in roster(data):
            prefix = f"inputs/{row['target']}/"
            values[prefix + "box.json"] = row["box_sha256"]
            for file in ("protein.pdb", "query.sdf"):
                values[prefix + file] = base[prefix + file]
        return values
    if panel in COMPANIONS:
        return {f"inputs/{r['target']}/{name}": r[name + "_sha256"]
                for r in companion_roster(panel, data / "companions") for name in ENGINE_FILES}
    original = data / "original"
    if panel in ("astex", "wierbowski", "posebusters"):
        with (original / "frozen-inputs.csv").open() as stream:
            return {f"inputs/{row['target']}/{name}": row[name + "_sha256"]
                    for row in csv.DictReader(stream) if row["panel"] == panel
                    for name in INPUTS if row[name + "_sha256"]}
    if panel == "tide":
        lines = (original / "tide/manifest.sha256").read_text().splitlines()
        return {name: sha for sha, name in (line.split() for line in lines) if name.startswith("inputs/")}
    if panel == "repairs":
        base = data / "corrections"
    elif panel == "posex":
        base = original / "posex"
    elif panel.endswith("-added"):
        base = data / "added" / panel.removesuffix("-added")
    else:
        raise ValueError(f"Unregistered panel {panel}")
    entries = json.loads((base / "input-manifest.json").read_text())
    return {name: sha for name, sha in entries.items() if name.startswith("inputs/")}


def box_fingerprint(path):
    """Avoid false mismatches from last-bit rounding in the Astex protein fit."""
    box = json.loads(path.read_text())
    if len(box) != 2 or not all(len(xyz) == 3 for xyz in box):
        raise ValueError("Expected a three-dimensional center and size")
    canonical = [round(float(n), 8) for xyz in box for n in xyz]
    return hashlib.sha256(json.dumps(canonical).encode()).hexdigest()


def check_inputs(root, panel, rows, *, require_marker=False, repaired=False):
    expected = hashes(panel)
    if repaired:
        if panel not in ("astex", "wierbowski-added"):
            raise ValueError(f"No input repairs for {panel}")
        expected.update(hashes("repairs"))
    apo = json.loads((ORIGINAL / "astex-apo-boxes.json").read_text()) if panel == "astex" else {}
    for row in rows:
        if row["status"] != "included":
            continue
        key = row["target"]
        for name in INPUTS:
            relative = f"inputs/{key}/{name}"
            path = root / relative
            if name == "site.sdf" and (relative not in expected or (not require_marker and not path.exists())):
                continue
            if not path.is_file() or relative not in expected:
                raise ValueError(f"Missing registered file or fingerprint for {relative}")
            if digest(path) == expected[relative]:
                continue
            if name == "box.json" and key in apo and box_fingerprint(path) == apo[key]:
                continue
            raise ValueError(f"Prepared file differs from the frozen input: {relative}")


def pose_fingerprint(path):
    """Compare the Astex reference molecule independent of which bonds carry wedges."""
    from rdkit import Chem

    records = Chem.SDMolSupplier(str(path), removeHs=False)
    if len(records) != 1 or records[0] is None:
        raise ValueError(f"Expected one readable reference in {path}")
    mol = records[0]
    conformer = mol.GetConformer()
    atoms = [(a.GetAtomicNum(), a.GetFormalCharge(), a.GetIsotope(), a.GetNumExplicitHs(),
              tuple(float(x) or 0.0 for x in conformer.GetAtomPosition(a.GetIdx())))
             for a in mol.GetAtoms()]
    bonds = sorted((sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx())), str(b.GetBondType()))
                   for b in mol.GetBonds())
    record = [atoms, bonds, Chem.MolToSmiles(mol, isomericSmiles=True)]
    return hashlib.sha256(json.dumps(record, separators=(",", ":")).encode()).hexdigest()


def reference_hashes(data=DATA):
    """Keys are unique across the original and added panels."""
    expected = {}
    for path in (data / "original/frozen-references.csv", data / "added/frozen-references.csv"):
        with path.open() as stream:
            for row in csv.DictReader(stream):
                key = row["target"]
                if key in expected:
                    raise ValueError(f"Duplicate reference: {key}")
                expected[key] = row["truth_sha256"]
    for line in (data / "original/tide/manifest.sha256").read_text().splitlines():
        sha, name = line.split()
        if name.startswith("answers/") and name.endswith("/truth.sdf"):
            key = name.split("/")[1]
            if key in expected:
                raise ValueError(f"Duplicate reference: {key}")
            expected[key] = sha
    return expected


def check_references(directory, rows, *, panel=None):
    """A wrong answer file invalidates the evaluation, even on a failed prediction."""
    if panel in COMPANIONS:
        expected = {r["target"]: r["truth.sdf_sha256"] for r in companion_roster(panel)}
    else:
        expected = reference_hashes()
    astex = json.loads((ORIGINAL / "astex-reference-poses.json").read_text())
    for row in rows:
        if row["status"] != "included":
            continue
        key = row["target"]
        path = directory / key / "truth.sdf"
        if not path.is_file():
            raise ValueError(f"Missing reference for {key}")
        if digest(path) == expected[key]:
            continue
        if key not in astex or pose_fingerprint(path) != astex[key]:
            raise ValueError(f"Experimental reference differs from the registered pose for {key}")

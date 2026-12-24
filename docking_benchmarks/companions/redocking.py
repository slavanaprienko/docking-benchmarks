"""Build a disjoint redocking companion from upstream PoseX self-docking cases."""

import json
from zipfile import ZipFile

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolAlign
from scipy.spatial import cKDTree

from ..fingerprints import DATA
from ..original.common import heavy_points, source_hash
from .common import Exclude, require
from .selection import blocked_entries, protein_groups


def case_files(archive, row):
    members = row["members"]
    protein = archive.read(members["protein"])
    start = archive.read(members["start"])
    truth = archive.read(members["selected_reference"])
    query, observed = [Chem.MolFromMolBlock(data.decode()) for data in (start, truth)]
    require(query is not None and observed is not None, "unreadable ligand")
    require(Chem.MolToSmiles(query) == Chem.MolToSmiles(observed), "ligand chemistry mismatch")
    require(len(Chem.GetMolFrags(query)) == 1, "disconnected ligand")
    # The alignment below is diagnostic only. Send the original starting file unchanged.
    require(rdMolAlign.AlignMol(Chem.Mol(query), observed) >= .01, "same starting conformer")
    xyz = heavy_points(observed)
    protein_xyz = [[float(line[i:i + 8]) for i in (30, 38, 46)]
                   for line in protein.decode().splitlines()
                   if line.startswith("ATOM  ") and line[76:78].strip() not in {"H", "D"}]
    require(protein_xyz, "missing protein coordinates")
    nearest = float(cKDTree(protein_xyz).query(xyz)[0].min())
    require(1.75 <= nearest <= 5, "unusual protein contact")
    # Use the same 24 Å cube and heavy-atom centroid as for PoseBusters v2.
    center = np.mean(xyz, axis=0).tolist()
    files = {"protein.pdb": protein, "query.sdf": start,
             "box.json": json.dumps([center, [24] * 3]).encode()}
    return files, truth


def prepare(sources, writer):
    path = sources / "posex_set.zip"
    source_hash(path, path.name)
    registration = json.loads((DATA / "added/posex/registration.json").read_text())
    blocked = blocked_entries(registration["roster"])
    cases = sorted((r for r in registration["roster"] if r["panel"] == "self"), key=lambda r: r["key"])
    if len(cases) != 718 or len({row["receptor_entry"] for row in cases}) != len(cases):
        raise ValueError("Expected 718 unique PoseX self-docking entries")
    selected = []
    with ZipFile(path) as archive:
        for row in cases:
            key = row["key"]
            if row["reference_entry"] != row["receptor_entry"]:
                raise ValueError(f"Expected a redocking case: {key}")
            if row["receptor_entry"] in blocked:
                writer.skip(key, blocked[row["receptor_entry"]])
                continue
            try:
                files, truth = case_files(archive, row)
            except Exclude as error:
                writer.skip(key, str(error))
                continue
            writer.add(key, key, files, truth)
            selected.append(row)
    groups = protein_groups(registration["entries"], selected)
    for key, row in writer.included.items():
        row["group"] = groups[key]

"""Reverse occupied Astex pairs without using a docked pose for panel selection."""

from collections import Counter
from dataclasses import replace
import gzip

import gemmi
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolHash
from scipy.spatial import cKDTree

from ..ccd import place, read_ccd_block, rows
from ..original.astex import (alternate_members, local_alignment, mol2_atoms,
                              native_members, protein_pdb)
from ..original.common import embed_query, frozen_rows, heavy_points, marker_box, source_hash
from ..sources import catalog, ensure
from .common import Exclude, require


def dictionary(archive, desired):
    """Read only required blocks from the dated wwPDB component dictionary."""
    blocks = {}
    with gzip.open(archive) as stream:
        buffered = b""
        while True:
            chunk = stream.read(2 ** 20)
            parts = (buffered + chunk).split(b"\ndata_")
            buffered = parts.pop() if chunk else b""
            for part in parts:
                part = part.removeprefix(b"data_")
                code = part.split(b"\n", 1)[0].strip().decode("ascii")
                if code in desired:
                    if code in blocks:
                        raise ValueError(f"Repeated dictionary block {code}")
                    blocks[code] = gemmi.cif.read_string(b"data_" + part).sole_block()
            if not chunk:
                break
    return blocks


def records(data):
    return [line for line in data.decode("ascii").splitlines()
            if line.startswith(("HETATM", "ATOM  ")) and line[76:78].strip() not in {"D", "H"}]


def component(data):
    lines = records(data)
    require(lines, "missing heavy atoms")
    residues = {line[17:27] for line in lines}
    require(len(residues) == 1, "multiple ligand residues")
    return lines[0][17:20].strip()


def observed(data, block):
    """Confirm an atom-for-atom assignment and the complete heavy-atom adjacency."""
    lines = records(data)
    by_name = {line[12:16].strip(): line for line in lines}
    require(len(by_name) == len(lines), "repeated atom name")
    try:
        ideal = Chem.RemoveHs(read_ccd_block(block)[0])
    except (ValueError, KeyError, RuntimeError) as error:
        raise Exclude("unusable component model") from error
    names = [atom.GetProp("ccd_name") for atom in ideal.GetAtoms()]
    if set(names) != by_name.keys():
        aliases = dict(rows(block, "_chem_comp_atom.", ("atom_id", "alt_atom_id")))
        names = [aliases.get(name) for name in names]
        require(set(names) == by_name.keys() and len(names) == len(lines), "component atom mismatch")
    require(len(names) == len(lines), "component atom mismatch")
    xyz, index = [], {}
    for atom, name in zip(ideal.GetAtoms(), names):
        line = by_name[name]
        require(line[76:78].strip().capitalize() == atom.GetSymbol(), "component element mismatch")
        index[int(line[6:11])] = atom.GetIdx()
        xyz.append([float(line[j:j + 8]) for j in (30, 38, 46)])
    require(len(index) == len(lines), "repeated atom serial")
    edges = set()
    for line in data.decode("ascii").splitlines():
        if not line.startswith("CONECT"):
            continue
        source = int(line[6:11])
        if source in index:
            for start in range(11, 31, 5):
                field = line[start:start + 5].strip()
                if field and int(field) in index:
                    edges.add(tuple(sorted((index[source], index[int(field)]))))
    bonds = {tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in ideal.GetBonds()}
    require(edges == bonds, "component connectivity mismatch")
    require(len(Chem.GetMolFrags(ideal)) == 1, "disconnected ligand")
    molecule = place(ideal, xyz)
    Chem.AssignStereochemistryFrom3D(molecule, replaceExistingTags=True)
    require(Chem.MolToSmiles(ideal) == Chem.MolToSmiles(molecule), "component stereochemistry mismatch")
    return molecule


def element_graph(mol):
    """Ignore charge, bond order and stereochemistry in the distinct-ligand check."""
    return rdMolHash.MolHash(mol, rdMolHash.HashFunction.ElementGraph)


def standard_elements(native):
    """Repair unambiguous element fields and omit isolated, ambiguous terminal atoms."""
    atoms, marker, query = native
    counts = Counter(a.residue_id for a in atoms)
    typed, fixed, omitted = [], 0, 0
    for index, atom in enumerate(atoms):
        if atom.name[0] == atom.element:
            typed.append(atom)
            continue
        if atom.element == "DU" and atom.name in {"C", "CA", "CB", "CG", "CD", "CE", "CZ", "OE1", "OE2"}:
            typed.append(replace(atom, element=atom.name[0]))
            fixed += 1
            continue
        # In two source structures a single atom labeled LYS N sits at a
        # chain break. Its type is either DU or O. Do not infer its identity.
        if (atom.name == "N" and atom.residue == "LYS" and atom.element in {"DU", "O"}
                and counts[atom.residue_id] == 1 and index > 0):
            point = np.asarray(atom.position)
            near = [a for a in atoms if a.name == "C" and a.residue_id == atom.residue_id - 1
                    and 1.2 <= np.linalg.norm(point - a.position) <= 1.3]
            if len(near) == 1 and np.linalg.norm(heavy_points(marker) - point, axis=1).min() > 20:
                omitted += 1
                continue
        raise ValueError(f"Unresolved element at protein atom {index + 1}")
    metadata = {"element_fixes": fixed, "omitted_terminal_atoms": omitted}
    return (typed, marker, query), metadata


def reverse_case(native, alternate, block):
    atoms, marker, _ = native
    bound = observed(alternate["ligand001.pdb"], block)
    identity = element_graph(bound)
    require(identity != element_graph(marker), "same ligand connectivity")
    donor = mol2_atoms(alternate["protein.mol2"])
    xyz = heavy_points(bound)
    closest = cKDTree([a.position for a in donor]).query(xyz)[0].min()
    require(closest >= 1.75, "possible covalent contact or overlap in source")
    require(closest <= 5, "ligand outside source pocket")
    try:
        origin, target, rotation, matches, rmsd, _ = local_alignment(donor, atoms, xyz)
    except ValueError as error:
        raise Exclude("insufficient local protein alignment") from error
    reference = place(bound, (xyz - origin) @ rotation + target)
    truth = Chem.MolToMolBlock(reference)
    restored = Chem.MolFromMolBlock(truth)
    smiles = Chem.MolToSmiles(bound)
    require(restored is not None and Chem.MolToSmiles(restored) == smiles, "reference SDF graph change")
    site = heavy_points(marker)
    meta = {"matched_ca": matches, "fit_angstrom": f"{rmsd:.4f}"}
    files = {"protein.pdb": protein_pdb(atoms), "box.json": marker_box(site)}
    return identity, smiles, meta, files, truth.encode()


def prepare(sources, writer):
    native_path = sources / "astex_diverse_set.tar.gz"
    alternate_path = sources / "astex_non_native_set.tar.gz"
    dictionary_path = sources / "components-20250101.cif.gz"
    for path in (native_path, alternate_path):
        source_hash(path, path.name)
    ensure(dictionary_path, catalog()[dictionary_path.name])
    roster = {r["target"]: r for r in frozen_rows("astex")}
    groups = {key[:4] for key in roster}
    native = {k: standard_elements(v) for k, v in native_members(native_path, groups).items()}
    wanted = set()
    seen = set()
    for key, alt in alternate_members(alternate_path):
        if key in seen or key not in roster:
            raise ValueError(f"Unexpected source pair {key}")
        seen.add(key)
        if ("ligand001.pdb" in alt) != (roster[key]["site"] == "1"):
            raise ValueError(f"Unregistered ligand occupancy for {key}")
        if "ligand001.pdb" not in alt:
            writer.skip(key, "apo receptor")
            continue
        try:
            wanted.add(component(alt["ligand001.pdb"]))
        except Exclude as error:
            writer.skip(key, str(error))
    if seen != set(roster):
        raise ValueError("Incomplete Astex source archive")
    blocks = dictionary(dictionary_path, wanted)
    candidates = {}
    for key, alt in alternate_members(alternate_path):
        if key in writer.decisions:
            continue
        code = component(alt["ligand001.pdb"])
        try:
            require(code in blocks, "missing component definition")
            candidates[key] = reverse_case(native[key[:4]][0], alt, blocks[code])
        except Exclude as error:
            writer.skip(key, str(error))

    # One orientation and one donor per receptor / element graph, ordered by PDB ID.
    used = set()
    for key in sorted(candidates):
        identity, smiles, meta, files, truth = candidates[key]
        group, donor = key.split("_")
        if (group, identity) in used:
            writer.skip(key, "repeated receptor and ligand connectivity")
            continue
        try:
            files["query.sdf"] = embed_query(smiles, max_iterations=0)
        except ValueError:
            writer.skip(key, "independent embedding or graph check failed")
            continue
        used.add((group, identity))
        writer.add(key, f"rev_{donor}_{group}", files, truth, group=group, **meta, **native[group][1])

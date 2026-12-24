"""Recreate the 1,112 eligible Astex Non-native cross-docks from CCDC archives."""

import argparse
from dataclasses import dataclass
import json
from pathlib import Path, PurePosixPath
import tarfile

import numpy as np
from rdkit import Chem
from scipy.spatial.distance import cdist

from .common import embed_query, heavy_points, marker_box, output_options, prepare_panel, source_hash

RESIDUES = frozenset("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())


@dataclass(frozen=True)
class ProteinAtom:
    name: str
    element: str
    residue: str
    residue_id: int
    position: tuple[float, float, float]


def mol2_atoms(data):
    """Read only standard-residue heavy atoms from the original MOL2 atom table."""
    text = data.decode()
    _, table = text.split("@<TRIPOS>ATOM\n", 1)
    atoms = []
    for line in table.split("@<TRIPOS>", 1)[0].splitlines():
        fields = line.split()
        if not fields:
            continue
        if len(fields) < 8:
            raise ValueError("Incomplete protein MOL2 atom row")
        _, name, x, y, z, kind, residue_id, label = fields[:8]
        element, residue = kind.split(".")[0].upper(), label[:3]
        if element == "H" or residue not in RESIDUES:
            continue
        position = tuple(map(float, (x, y, z)))
        if not np.isfinite(position).all():
            raise ValueError("Nonfinite protein atom coordinate")
        atoms.append(ProteinAtom(name, element, residue, int(residue_id), position))
    if not atoms:
        raise ValueError("No standard-residue heavy atoms in MOL2 file")
    return atoms


def protein_pdb(atoms):
    """Serialize the standard-residue atoms using the original PDB layout."""
    lines = []
    for serial, atom in enumerate(atoms, 1):
        x, y, z = atom.position
        name = f" {atom.name:<3}" if len(atom.name) < 4 else atom.name
        lines.append(f"ATOM  {serial:5d} {name} {atom.residue:3s} A{atom.residue_id:4d}    "
                     f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {atom.element:>2s}  \n")
    return ("".join(lines) + "END\n").encode()


def native_ligand(data):
    """Normalize the original MOL terminator and neutral tetravalent nitrogens."""
    block = data.decode().rstrip("\r\n") + "\n"
    if "M  END" not in block:
        block += "M  END\n"
    molecule = Chem.MolFromMolBlock(block, sanitize=False, removeHs=False)
    if molecule is None:
        raise ValueError("Unreadable native Astex ligand")
    for atom in molecule.GetAtoms():
        if (atom.GetAtomicNum() == 7 and atom.GetFormalCharge() == 0
                and sum(bond.GetBondTypeAsDouble() for bond in atom.GetBonds()) == 4):
            atom.SetFormalCharge(1)
    Chem.SanitizeMol(molecule)
    return Chem.RemoveHs(molecule)


def ca_coordinates(atoms):
    ca = [atom for atom in atoms if atom.name == "CA"]
    if not ca:
        raise ValueError("Protein has no standard-residue C-alpha atoms")
    return np.array([atom.position for atom in ca]), np.array([atom.residue for atom in ca])


def local_alignment(native_atoms, receptor_atoms, ligand_points):
    """Match same-residue reciprocal nearest C-alpha atoms and fit the protein frame."""
    x, x_residue = ca_coordinates(native_atoms)
    y, y_residue = ca_coordinates(receptor_atoms)
    local = cdist(x, ligand_points).min(axis=1) <= 10.
    x, x_residue = x[local], x_residue[local]
    if len(x) < 6:
        raise ValueError("Fewer than six native pocket C-alpha atoms")
    distances = cdist(x, y)
    distances[x_residue[:, None] != y_residue[None, :]] = np.inf
    forward, reverse = distances.argmin(1), distances.argmin(0)
    index = np.arange(len(x))
    matched = (reverse[forward] == index) & (distances[index, forward] <= 3.5)
    x, y = x[matched], y[forward[matched]]
    if len(x) < 6:
        raise ValueError("Fewer than six same-residue reciprocal pocket matches")
    origin, target = x.mean(0), y.mean(0)
    u, _, vt = np.linalg.svd((x - origin).T @ (y - target))
    if np.linalg.det(u @ vt) < 0:
        u[:, -1] *= -1
    rotation = u @ vt
    aligned = (x - origin) @ rotation + target
    error = float(np.sqrt(np.square(aligned - y).sum(1).mean()))
    if error > 2.:
        raise ValueError(f"Local protein fit exceeds 2 Å: {error}")
    return origin, target, rotation, len(x), error, aligned.mean(0)


def marker_molecule(data):
    """Make a bondless, heavy-atom site marker from one receptor-bound ligand file."""
    builder = Chem.RWMol()
    points = []
    for line in data.decode().splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        element = line[76:78].strip().capitalize()
        atom = Chem.Atom(element)
        if atom.GetAtomicNum() <= 1:
            continue
        atom.SetNoImplicit(True)
        builder.AddAtom(atom)
        points.append(tuple(float(line[index:index + 8]) for index in (30, 38, 46)))
    if not points:
        raise ValueError("Empty receptor-bound site marker")
    molecule = builder.GetMol()
    conformer = Chem.Conformer(len(points))
    conformer.Set3D(True)
    for index, point in enumerate(points):
        conformer.SetAtomPosition(index, point)
    molecule.AddConformer(conformer)
    return molecule


def native_members(archive, groups):
    wanted = {f"astex_diverse_set/{group.lower()}/{name}" for group in groups for name in ("protein.mol2", "ligand.mol")}
    result = {}
    with tarfile.open(archive, "r|gz") as stream:
        for member in stream:
            name = member.name.removeprefix("./")
            if member.isfile() and name in wanted:
                if name in result:
                    raise ValueError(f"Duplicate native member: {name}")
                result[name] = stream.extractfile(member).read()
    if set(result) != wanted:
        raise ValueError(f"Native archive lacks {len(wanted - set(result))} source files")
    grouped = {}
    for group in groups:
        prefix = f"astex_diverse_set/{group.lower()}/"
        ligand = native_ligand(result[prefix + "ligand.mol"])
        query = embed_query(Chem.MolToSmiles(ligand, isomericSmiles=True), max_iterations=0)
        grouped[group] = (mol2_atoms(result[prefix + "protein.mol2"]), ligand, query)
    return grouped


def alternate_members(archive):
    """Read one contiguous non-native case at a time without extracting the archive."""
    previous, files = None, {}
    with tarfile.open(archive, "r|gz") as stream:
        for member in stream:
            parts = PurePosixPath(member.name.removeprefix("./")).parts
            if not member.isfile() or len(parts) != 4 or parts[0] != "astex_non_native_set" or parts[3] not in ("protein.mol2", "ligand001.pdb"):
                continue
            _, group, receptor, name = parts
            key = group.upper() + "_" + receptor.upper()
            if previous is not None and key != previous:
                yield previous, files
                files = {}
            previous = key
            if name in files:
                raise ValueError(f"Duplicate non-native member {key}/{name}")
            files[name] = stream.extractfile(member).read()
    if previous is not None:
        yield previous, files


def case_files(native, alternate, row):
    native_atoms, ligand, query = native
    receptor_atoms = mol2_atoms(alternate["protein.mol2"])
    origin, target, rotation, matches, rmsd, apo_center = local_alignment(
        native_atoms, receptor_atoms, heavy_points(ligand))
    if matches != int(row["ca_matches"]) or abs(rmsd - float(row["fit_A"])) > .00050001:
        raise ValueError(f"Local fit differs from frozen metadata: {matches} C-alpha matches, {rmsd:.6f} Å")
    truth = Chem.Mol(ligand)
    conformer = truth.GetConformer()
    xyz = (conformer.GetPositions() - origin) @ rotation + target
    for index, point in enumerate(xyz):
        conformer.SetAtomPosition(index, point)
    files = {"protein.pdb": protein_pdb(receptor_atoms), "query.sdf": query}
    occupied = "ligand001.pdb" in alternate
    if occupied != (row["site"] == "1"):
        raise ValueError("Archive occupancy differs from frozen roster")
    if occupied:
        marker = marker_molecule(alternate["ligand001.pdb"])
        files["site.sdf"] = Chem.MolToMolBlock(marker).encode()
        files["box.json"] = marker_box(heavy_points(marker))
    else:
        files["box.json"] = json.dumps([apo_center.tolist(), [24.] * 3]).encode()
    return files, Chem.MolToMolBlock(truth).encode()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--diverse", type=Path, required=True, help="astex_diverse_set.tar.gz")
    parser.add_argument("--non-native", type=Path, required=True, help="astex_non_native_set.tar.gz")
    output_options(parser)
    args = parser.parse_args()
    fingerprints = {"astex_diverse_set.tar.gz": source_hash(args.diverse, "astex_diverse_set.tar.gz"),
                    "astex_non_native_set.tar.gz": source_hash(args.non_native, "astex_non_native_set.tar.gz")}

    def prepare(writer):
        groups = {row["group"] for row in writer.frozen.values()}
        native = native_members(args.diverse, groups)
        for key, alternate in alternate_members(args.non_native):
            if key not in writer.frozen:
                raise ValueError(f"Unexpected cross-dock case in pinned archive: {key}")
            row = writer.frozen[key]
            try:
                files, truth = case_files(native[row["group"]], alternate, row)
            except (KeyError, ValueError, RuntimeError, AttributeError, np.linalg.LinAlgError) as error:
                writer.add(key, error=str(error))
            else:
                writer.add(key, files, truth)

    return prepare_panel("astex", args, fingerprints, prepare)


if __name__ == "__main__":
    raise SystemExit(main())

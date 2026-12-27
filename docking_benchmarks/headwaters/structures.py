"""Turn one crystal structure into a receptor, a graph-only start and a separate label."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import string
from tempfile import TemporaryDirectory

import gemmi
import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem
from scipy.spatial import cKDTree

from ..ccd import place, read_ccd
from .chemistry import features
from .common import digest, index, records, require, write_json, write_rows

METALS = {"Mg", "Ca", "Zn", "Mn", "Fe", "Co", "Ni", "Cu", "Na", "K"}
AMINO = set("ALA ARG ASN ASP CYS GLU GLN GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())
FILES = ("protein.pdb", "query.sdf", "native.sdf", "profile.json")


class Rejected(ValueError):
    """A declared crystallographic or chemical exclusion."""


def check(value, reason):
    if not value:
        raise Rejected(reason)


def sdf(mol):
    """Discard all upstream property fields, including names and poses."""
    m = Chem.Mol(mol)
    m.SetProp("_Name", "")
    return (Chem.MolToMolBlock(m) + "$$$$\n").encode("ascii")


def conformer(smiles):
    """The entire start-generation interface is one isomeric SMILES string."""
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = 17
    params.numThreads = 1
    params.clearConfs = True
    if AllChem.EmbedMolecule(m, params) != 0:
        params.useRandomCoords = True
        check(AllChem.EmbedMolecule(m, params) == 0, "embedding")
    if AllChem.MMFFHasAllMoleculeParams(m):
        AllChem.MMFFOptimizeMolecule(m, maxIters=500)
    elif AllChem.UFFHasAllMoleculeParams(m):
        AllChem.UFFOptimizeMolecule(m, maxIters=500)
    xyz = m.GetConformer().GetPositions()
    heavy = [a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() > 1]
    check(np.isfinite(xyz).all(), "embedding_nonfinite")
    return place(m, xyz - xyz[heavy].mean(0))


def observed_graph(ccd, residue, row):
    try:
        ideal = Chem.RemoveHs(read_ccd(ccd)[0])
    except (ValueError, KeyError, RuntimeError) as exc:
        raise Rejected("ccd") from exc
    check(
        all(
            a.GetSymbol() in {"C", "N", "O", "S", "P", "F", "Cl", "Br", "I", "B"} for a in ideal.GetAtoms()
        ),
        "elements",
    )
    check(len(Chem.GetMolFrags(ideal)) == 1, "disconnected")
    names = [a.GetProp("ccd_name") for a in ideal.GetAtoms()]
    atoms = [a for a in residue if not a.element.is_hydrogen]
    by_name = {a.name: a for a in atoms}
    check(
        len(atoms) == len(by_name) == len(names) == row["heavy"] and set(names) == by_name.keys(),
        "incomplete_ligand",
    )
    for name, atom in zip(names, ideal.GetAtoms()):
        check(atom.GetAtomicNum() == by_name[name].element.atomic_number, "element_mismatch")
        check(by_name[name].occ >= 0.8999 and not by_name[name].has_altloc(), "ligand_disorder")
    xyz = np.array([list(by_name[n].pos) for n in names])
    check(np.isfinite(xyz).all(), "ligand_coordinates")
    smiles = Chem.MolToSmiles(ideal)
    truth = place(ideal, xyz)
    Chem.AssignStereochemistryFrom3D(truth, replaceExistingTags=True)
    check(Chem.MolToSmiles(truth) == smiles, "observed_stereochemistry")
    check(
        features(ideal)["connectivity"] == features(Chem.MolFromSmiles(row["smiles"]))["connectivity"],
        "template_connectivity",
    )
    return smiles, truth, xyz


def selected_atoms(residue):
    """One compatible alternate per residue. Hydrogen atoms never enter the receptor."""
    real = [a for a in residue if not a.element.is_hydrogen and a.occ > 0]
    by_alt = defaultdict(list)
    for a in real:
        if a.has_altloc():
            by_alt[a.altloc].append(a.occ)
    if by_alt:
        best = min(by_alt, key=lambda x: (-sum(by_alt[x]), x))
        real = [a for a in real if not a.has_altloc() or a.altloc == best]
    check(len(real) == len({a.name for a in real}), "duplicate_receptor_atom")
    return real


def line(serial, atom, residue, chain, number, metal):
    name = atom.name
    symbol = atom.element.name.upper()
    check(len(name) <= 4 and len(residue) <= 3 and len(chain) == 1, "pdb_field")
    if len(name) < 4 and len(symbol) == 1:
        name = " " + name
    x, y, z = atom.pos
    check(
        0 < number <= 9999
        and serial <= 99999
        and all(np.isfinite(v) and -999.999 <= v <= 9999.999 for v in (x, y, z)),
        "pdb_limits",
    )
    kind = "HETATM" if metal else "ATOM  "
    check(np.isfinite(atom.b_iso) and np.isfinite(atom.occ), "receptor_nonfinite")
    b = min(999.99, max(0.0, atom.b_iso))
    return (
        f"{kind}{serial:5d} {name:<4s} {residue:>3s} {chain}{number:4d}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}{atom.occ:6.2f}{b:6.2f}          {symbol:>2s}  \n"
    )


def receptor(model):
    """Retain the full protein in its deposited frame and simple monatomic metals."""
    output, chains, metal_xyz = [], [], []
    for chain in model:
        records, groups = [], []
        for r in chain:
            poly = r.entity_type == gemmi.EntityType.Polymer
            metal = not poly and len(r) == 1 and r[0].element.name in METALS
            if not (poly or metal):
                continue
            atoms = selected_atoms(r)
            if not atoms:
                continue
            if poly:
                check(gemmi.find_tabulated_residue(r.name).is_amino_acid(), "non_protein_polymer")
            records.append((r, metal, atoms))
        if not records:
            continue
        check(len(chains) < 62, "too_many_chains")
        label = (string.ascii_uppercase + string.ascii_lowercase + string.digits)[len(chains)]
        for number, (residue, metal, atoms) in enumerate(records, 1):
            for atom in atoms:
                output.append(line(len(output) + 1, atom, residue.name, label, number, metal))
            if metal:
                metal_xyz.append(list(atoms[0].pos))
                continue
            groups.append((residue.subchain, residue.name, {a.name: list(a.pos) for a in atoms}))
        chains.append(groups)
    return "".join(output + ["END\n"]).encode("ascii"), chains, metal_xyz


def pocket(chains, metals, xyz, row):
    tree = cKDTree(xyz)
    choices, touch, minimum, incomplete = [], 0, np.inf, 0
    relevant = {c.split(".")[-1] for c in row["chains"]}
    represented = set()
    for i, chain in enumerate(chains):
        segment, contacts = [], 0
        for subchain, name, atoms in chain:
            dist = float(tree.query(list(atoms.values()))[0].min())
            if dist < 5.0:
                touch += 1
                if subchain in relevant:
                    represented.add(subchain)
                    contacts += 1
                if name not in AMINO or not {"CA", "N", "C", "O"} <= atoms.keys():
                    incomplete += 1
            minimum = min(minimum, dist)
            if subchain in relevant and name in AMINO and all(k in atoms for k in ("N", "CA", "C")):
                segment.append(
                    [
                        gemmi.find_tabulated_residue(name).one_letter_code,
                        *(atoms[k] for k in ("N", "CA", "C")),
                    ]
                )
        if contacts and segment:
            choices.append((-contacts, i, segment))
    check(choices and relevant <= represented, "assembly")
    check(touch >= 5 and -min(choices)[0] >= 4, "few_contacts")
    check(not incomplete, "pocket_backbone")
    check(minimum >= 1.45, "native_overlap")
    check(not metals or float(tree.query(metals)[0].min()) >= 1.25, "metal_overlap")
    count, i, segment = min(choices)
    check(len(segment) >= 30, "short_chain")
    sequence = "".join(v[0] for v in segment)
    coords = [v[1:] for v in segment]
    return {
        "sequence": sequence,
        "backbone": coords,
        "chain": i,
        "contacts": -count,
        "chains": len(choices),
        "heavy": xyz.tolist(),
        "closest": round(minimum, 4),
    }


def prepare(row, raw, dest):
    p = row["pdb"]
    source = raw / "structures" / f"{p}.cif.gz"
    ccd = raw / "components" / (row["ccd"] + ".cif")
    structure = gemmi.read_structure(str(source))
    require(structure.name.upper() == p and len(structure) > 0, f"Wrong structure {p}")
    model = structure[0]
    copies = [r for chain in model for r in chain if r.subchain == row["asym"] and r.name == row["ccd"]]
    check(len(copies) == 1, "copy")
    protein, chains, metals = receptor(model)
    smiles, observed, coords = observed_graph(ccd, copies[0], row)
    profile = pocket(chains, metals, coords, row)
    try:
        start = conformer(smiles)
    except (RuntimeError, TypeError) as exc:
        raise Rejected("embedding") from exc
    query, truth = sdf(start), sdf(observed)
    # Re-read exactly what the evaluator will see, including wedge and double-bond stereo.
    for blob in (truth, query):
        m = next(iter(Chem.ForwardSDMolSupplier(BytesIO(blob))))
        check(m is not None and Chem.MolToSmiles(m) == smiles, "sdf_roundtrip")
    (dest / "protein.pdb").write_bytes(protein)
    (dest / "query.sdf").write_bytes(query)
    (dest / "native.sdf").write_bytes(truth)
    write_json(dest / "profile.json", profile)
    return dict(
        pdb=p,
        source_sha256=digest(source),
        ccd_sha256=digest(ccd),
        files={f: digest(dest / f) for f in FILES},
        chemistry=features(observed),
        contacts=profile["contacts"],
        chains=profile["chains"],
        closest=profile["closest"],
        sequence=sha256(profile["sequence"].encode()).hexdigest(),
    )


def process(args):
    row, raw, out = args
    dest = out / row["pdb"]
    try:
        with TemporaryDirectory(dir=out) as tmp:
            directory = Path(tmp) / "entry"
            directory.mkdir()
            info = prepare(row, raw, directory)
            require(not dest.exists(), f"Output already exists {dest}")
            directory.rename(dest)
        return dict(info, status="pass")
    except Rejected as e:
        return dict(pdb=row["pdb"], status=str(e))


def run(inventory, raw, output, workers):
    require(rdBase.rdkitVersion == "2023.09.5", "Use the pinned preparation RDKit")
    require(workers >= 1, "Invalid worker count")
    require(not output.exists(), f"Output already exists {output}")
    output.mkdir(parents=True)
    rows = list(records(inventory))
    index(rows, "pdb")
    work = ((row, raw, output) for row in rows)
    with ProcessPoolExecutor(workers) as pool:
        results = list(pool.map(process, work, chunksize=4))
    write_rows(output / "structures.jsonl.gz", results)
    print(Counter(r["status"] for r in results))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inventory", type=Path)
    p.add_argument("raw", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--workers", type=int, default=1)
    a = p.parse_args()
    run(a.inventory, a.raw, a.output, a.workers)

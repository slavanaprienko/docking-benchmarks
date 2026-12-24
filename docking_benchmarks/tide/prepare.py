"""Freeze the input and evaluator trees separately. Run from the repository root."""
import argparse
from pathlib import Path
import collections
import csv
import hashlib
import json

import gemmi
import numpy as np
from rdkit import Chem
from scipy.spatial.distance import cdist

from docking_benchmarks.ccd import read_ccd
from docking_benchmarks.site import site_box

here = Path(__file__).resolve().parents[2] / "datasets/original/tide"
standard = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())


def structure(entry, component, data):
    chain = gemmi.read_structure(str(data / (entry + ".cif.gz")))[0]["A"]
    ideal = Chem.RemoveHs(read_ccd(data / (component + ".cif"))[0])
    protein = gemmi.Chain("A")
    ca, points = {}, []
    for residue in chain:
        copy = residue.clone()
        for i in reversed(range(len(copy))):
            a = copy[i]
            if a.altloc not in ("\0", "A") or a.occ <= 0 or a.element.is_hydrogen:
                del copy[i]
            else:
                a.altloc = "\0"
        if copy.name == component and not points:
            atoms = {a.name: a for a in copy}
            match = [atoms.get(a.GetProp("ccd_name")) for a in ideal.GetAtoms()]
            if all(a and a.element.atomic_number == i.GetAtomicNum() for a, i in zip(match, ideal.GetAtoms())):
                points = [list(a.pos) for a in match]
        if copy.name in standard and len(copy):
            protein.add_residue(copy)
            if copy.get_ca():
                ca[str(copy.seqid), copy.name] = list(copy.get_ca().pos)
    if not points:
        raise ValueError("incomplete ligand " + entry)
    return protein, ca, ideal, np.array(points)


def place(mol, points, path):
    m = Chem.Mol(mol)
    for i, xyz in enumerate(points):
        m.GetConformer().SetAtomPosition(i, xyz)
    Chem.MolToMolFile(m, str(path))


def prepare(row, root, data):
    a, ca, marker, x = structure(row["receptor"], row["site"], data)
    _, cb, query, y = structure(row["query"], row["ligand"], data)
    if Chem.MolToSmiles(marker) == Chem.MolToSmiles(query) or len(Chem.GetMolFrags(query)) != 1:
        raise ValueError("graph")
    keys = sorted(ca.keys() & cb.keys())
    u, v = (np.array([m[k] for k in keys]).reshape(-1, 3) for m in (ca, cb))
    near = cdist(u, x).min(1) <= 10
    u, v = u[near], v[near]
    if len(u) < 8:
        raise ValueError("insufficient shared CA")
    left, _, right = np.linalg.svd((v-v.mean(0)).T @ (u-u.mean(0)))
    left[:, -1] *= np.sign(np.linalg.det(left @ right))
    rot = left @ right
    shift = u.mean(0) - v.mean(0) @ rot
    fit = np.sqrt(np.mean(np.sum((v @ rot + shift - u)**2, axis=1)))
    truth = y @ rot + shift
    gap = np.linalg.norm(truth.mean(0) - x.mean(0))
    if not (fit <= 2 and gap <= 6):
        raise ValueError("protein fit" if fit > 2 else "site separation")
    inputs, refs = [root / part / row["target"] for part in ("inputs", "answers")]
    for path in (inputs, refs):
        path.mkdir(exist_ok=True, parents=True)
    st = gemmi.Structure()
    st.add_model(gemmi.Model("1"))
    st[0].add_chain(a)
    st.write_minimal_pdb(str(inputs / "protein.pdb"))
    place(marker, x, inputs / "site.sdf")
    Chem.MolToMolFile(query, str(inputs / "query.sdf"))
    place(query, truth, refs / "truth.sdf")
    (inputs / "box.json").write_text(json.dumps(site_box(inputs / "site.sdf")))
    return len(u), round(float(fit), 4), round(float(gap), 4)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("build/tide"))
    parser.add_argument("--data", type=Path, help="Raw structure and CCD cache (default ROOT/data)")
    args = parser.parse_args()
    root = args.root
    data = args.data or root / "data"
    blocked = set((here / "original-excluded-endpoints.txt").read_text().split())
    root.mkdir(parents=True, exist_ok=True)
    counts = collections.Counter()
    included = []
    with (root / "ledger.csv").open("w") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(["target", "status", "shared_ca", "fit_A", "centroid_gap_A"])
        for row in csv.DictReader((here / "candidates.csv").open()):
            try:
                if blocked.intersection((row["receptor"], row["query"])):
                    raise ValueError("overlap")
                details = prepare(row, root, data)
                status = "included"
                included.append(dict(target=row["target"], status=status, group=row["target"]))
            except ValueError as exc:
                status, details = str(exc), [""] * 3
            counts[status] += 1
            out.writerow([row["target"], status, *details])
    print(counts)
    with (root / "roster.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, ("target", "status", "group"), lineterminator="\n")
        writer.writeheader()
        writer.writerows(included)
    with (root / "manifest.sha256").open("w") as f:
        for part, directory in (("data", data), ("inputs", root / "inputs"), ("answers", root / "answers")):
            for path in sorted(directory.rglob("*")):
                if path.is_file():
                    print(hashlib.sha256(path.read_bytes()).hexdigest(), " " + str(Path(part) / path.relative_to(directory)), file=f)


if __name__ == "__main__":
    main()

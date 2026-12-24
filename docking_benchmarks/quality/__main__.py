"""Read staged inputs and references only, without consulting benchmark predictions."""

import argparse
import csv
from pathlib import Path
from tempfile import TemporaryDirectory

from . import COLUMNS, PANELS
from ..evaluate import references, validate_roster
from ..run import box


def reference_path(root, panel):
    special = {"astex-sites": "work/astex-answers", "tide": "build/tide/answers", "tide-added": "build/tide-answers",
               "posex": "sources/posex_set.zip", "posex-added": "sources/posex_set.zip",
               "astex-reverse": "work/prepared/astex-reverse/answers",
               "redocking": "work/prepared/redocking/answers"}
    return root / special.get(panel, f"work/{panel}-answers")


def heavy(mol):
    """Keep elements and adjacency. Protonation, stereo and bond order are outside this test."""
    from rdkit import Chem
    import numpy as np

    if mol is None or not mol.GetNumConformers():
        raise ValueError("Missing coordinates")
    graph = Chem.RWMol()
    index = {}
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() > 1:
            index[atom.GetIdx()] = graph.AddAtom(Chem.Atom(atom.GetAtomicNum()))
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if i in index and j in index:
            graph.AddBond(index[i], index[j], Chem.BondType.SINGLE)
    xyz = np.asarray(mol.GetConformer().GetPositions())[list(index)]
    if not index or not np.isfinite(xyz).all():
        raise ValueError("Missing or non-finite heavy-atom coordinates")
    return graph.GetMol(), xyz


def compare_start(query, answer):
    """Compare equivalent point sets without assuming a common SDF atom order."""
    import numpy as np

    left, a = query
    right, b = answer
    match = (left.GetNumAtoms() == right.GetNumAtoms() and left.GetNumBonds() == right.GetNumBonds()
             and right.HasSubstructMatch(left))
    if not match:
        return False, False, False
    def spectrum(points):
        i, j = np.triu_indices(len(points), k=1)
        return np.sort(np.linalg.norm(points[i] - points[j], axis=1))

    shape = np.allclose(spectrum(a), spectrum(b), rtol=0, atol=0.001)
    same = False
    if shape:
        elements = [np.array([atom.GetAtomicNum() for atom in m.GetAtoms()]) for m in (left, right)]
        separation = np.linalg.norm(a[:, None] - b[None, :], axis=2)
        overlap = (separation <= 0.001) & (elements[0][:, None] == elements[1][None, :])
        same = bool(overlap.any(axis=0).all() and overlap.any(axis=1).all())
    return True, bool(shape), same


def gap(xyz, center, size):
    """Euclidean distance from the heavy-atom centroid to the closed search box."""
    import numpy as np

    outside = np.abs(np.mean(xyz, axis=0) - center) - np.array(size) / 2
    return float(np.linalg.norm(np.maximum(outside, 0)))


def approximate_frame(cmd, files, center, points):
    """PoseX only. Use the registered box center as a fixed proxy for the predicted site."""
    import numpy as np
    from pymol import CmdException

    cmd.reinitialize()
    cmd.set("retain_order", 1)
    cmd.set("max_threads", 1)
    cmd.load(str(files["protein"]), "input_protein")
    cmd.load(str(files["reference_protein"]), "native_protein")
    cmd.pseudoatom("center_point", pos=center)
    for i, point in enumerate(points):
        cmd.pseudoatom("answer_points", name=f"C{i}", pos=point.tolist())
    for name, marker in (("native", "answer_points"), ("input", "center_point")):
        cmd.select(name + "_site", f"br. (%{name}_protein and name CA+C+N) w. 10.0 for %{marker}")
    try:
        fit = cmd.align("native_site", "input_site")
        if not fit or fit[1] < 20 or not 0 <= fit[0] <= 2.5:
            return None
        cmd.matrix_copy("native_protein", "answer_points")
        aligned = cmd.get_coords("answer_points", state=1)
    except CmdException:
        return None
    if aligned is None or aligned.shape != points.shape or not np.isfinite(aligned).all():
        return None
    return aligned


def inspect(source, truth, posex):
    from rdkit import Chem
    from ..independent.alignment import load_ref

    query = heavy(Chem.SDMolSupplier(str(source / "query.sdf"), sanitize=False, removeHs=False)[0])
    center, size = box(source)
    with TemporaryDirectory() as scratch:
        if posex:
            cmd, archive, entries = posex
            members = entries[source.name]["members"]
            files = load_ref(archive, {"members": {
                "protein": members["protein"], "ligands": members["references"],
                "reference_protein": members["reference_protein"]}}, Path(scratch))
            truth = files["ligands"]
            if (source / "protein.pdb").read_bytes() != files["protein"].read_bytes():
                raise ValueError(f"Unexpected receptor at {source.name}")
        answers = list(Chem.SDMolSupplier(str(truth), sanitize=False, removeHs=False))
        if not answers:
            raise ValueError(f"No reference at {source.name}")
        starts, gaps = [], []
        for mol in answers:
            ref = heavy(mol)
            starts.append(compare_start(query, ref))
            points = approximate_frame(cmd, files, center, ref[1]) if posex else ref[1]
            if points is not None:
                gaps.append(gap(points, center, size))
    # Do not call a site distant if even one possible reference could not be placed.
    return dict(case=source.name, references=len(answers), placed=len(gaps),
                connectivity=int(any(x[0] for x in starts)), same_distances=int(any(x[1] for x in starts)),
                same_coordinates=int(any(x[2] for x in starts)),
                centroid_gap_angstrom=f"{min(gaps):.4f}" if len(gaps) == len(answers) else "")


def scan(root, panel):
    inputs = root / "work" / "inputs" / panel
    answers = reference_path(root, panel)
    rows = validate_roster(inputs, panel)
    with references(answers, panel, rows) as posex:
        for row in rows:
            key = row["target"]
            metrics = inspect(inputs / "inputs" / key, answers / key / "truth.sdf", posex)
            yield dict(panel=panel, **metrics)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("."), help="Root prepared by benchmark.sh")
    parser.add_argument("--panels", nargs="+", choices=(*PANELS, "astex-sites"), default=PANELS)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if len(set(args.panels)) != len(args.panels) or args.output.exists():
        parser.error("Choose distinct panels and a new output path")
    rows = []
    for panel in args.panels:
        before = len(rows)
        rows.extend(scan(args.root, panel))
        print(f"{panel}: {len(rows)-before} checked", flush=True)
    with args.output.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()

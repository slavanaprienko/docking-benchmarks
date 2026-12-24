"""Check the published PoseX-CD boxes in a whole-protein frame, independent of any prediction."""

import argparse
from collections import Counter
import csv
from io import BytesIO, StringIO
import json
from pathlib import Path
from zipfile import ZipFile

from ..case import boxes
from ..cpu.audit import require
from ..evaluate import DATA, POSEX_SHA256
from ..run import digest

FILE = "datasets/metadata/posex-frames.csv"
COLUMNS = ("panel", "case", "references", "input_ca", "reference_ca", "matching_ca",
           "protein_rmsd_angstrom", "centroid_gap_angstrom")


def enough(shared, left, right):
    return shared >= 20 and 5 * shared >= 4 * min(left, right)


def transform(reference, receptor):
    """Match Cα atoms by deposited labels and fit one proper rotation to all correspondences."""
    import numpy as np

    keys = sorted(reference.keys() & receptor.keys())
    if not enough(len(keys), len(reference), len(receptor)):
        return None
    x, y = (np.array([table[k] for k in keys]) for table in (reference, receptor))
    left, _, right = np.linalg.svd((x - x.mean(0)).T @ (y - y.mean(0)))
    rotation = left @ np.diag([1., 1., np.sign(np.linalg.det(left @ right))]) @ right
    shift = y.mean(0) - x.mean(0) @ rotation
    error = float(np.sqrt(np.sum((x @ rotation + shift - y) ** 2) / len(keys)))
    require(np.isfinite(error), "Nonfinite protein RMSD")
    return error, rotation, shift


def reconstruct(archive):
    import gemmi
    from rdkit import Chem
    from ..independent.prepare_expansion import alpha
    from .__main__ import gap, heavy

    require(digest(archive) == POSEX_SHA256, "The PoseX archive differs from the registered source")
    entries = json.loads((DATA / "added/posex/registration.json").read_text())["roster"]
    sources = {r["key"]: r["members"] for r in entries if r["panel"] == "cross"}
    output = StringIO()
    writer = csv.writer(output, lineterminator="\n")
    writer.writerow(COLUMNS)
    with ZipFile(archive) as structures:
        for key, (panel, (center, size)) in boxes().items():
            if panel not in ("posex", "posex-added"):
                continue
            names = sources[key]
            receptor, reference = (alpha(gemmi.read_pdb_string(structures.read(names[field]))[0])
                                   for field in ("protein", "reference_protein"))
            result = transform(reference, receptor)
            ligands = BytesIO(structures.read(names["references"]))
            points = [heavy(m)[1] for m in Chem.ForwardSDMolSupplier(ligands, sanitize=False, removeHs=False)]
            rmsd = distance = ""
            if result is not None:
                error, rotation, shift = result
                rmsd = f"{error:.6f}"
                if error <= 2.5:
                    distance = f"{min(gap(p @ rotation + shift, center, size) for p in points):.4f}"
            writer.writerow([panel, key, len(points), len(receptor), len(reference),
                             len(reference.keys() & receptor.keys()), rmsd, distance])
    return output.getvalue()


def check(root):
    from ..leaderboard.model import number, read_rows

    local = {row["case"]: row for row in read_rows(root, "datasets/quality.csv")
             if row["panel"] in ("posex", "posex-added")}
    require(len(local) == 926, "Expected both PoseX-CD panels")
    counts, unusual = Counter(), []
    for row in read_rows(root, FILE):
        key = row["case"]
        item = local.pop(key, {})
        require(tuple(row) == COLUMNS and item.get("panel") == row["panel"]
                and item["references"] == row["references"], f"Frame roster changed at {key}")
        a, b, n = (int(row[k]) for k in ("input_ca", "reference_ca", "matching_ca"))
        rmsd, gap = (number(row[k]) for k in ("protein_rmsd_angstrom", "centroid_gap_angstrom"))
        require(0 <= n <= min(a, b) and (rmsd is not None) == enough(n, a, b)
                and (gap is not None) == (rmsd is not None and rmsd <= 2.5), f"Invalid frame check at {key}")
        complete = bool(item["centroid_gap_angstrom"])
        status = "few" if rmsd is None else "high" if gap is None else "inside" if gap == 0 else "outside"
        counts[complete, status] += 1
        if status == "outside" or (not complete and status != "inside"):
            unusual.append((row, item["centroid_gap_angstrom"]))
    require(not local, "Missing PoseX-CD frame checks")
    return counts, unusual


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=Path("sources/posex_set.zip"))
    parser.add_argument("--output", type=Path, help="Write a fresh CSV instead of comparing with the published file")
    args = parser.parse_args()
    result = reconstruct(args.archive)
    if args.output:
        with args.output.open("x", newline="") as output:
            output.write(result)
    else:
        require(result == (DATA.parent / FILE).read_text(), "Whole-protein frame checks differ")
        check(DATA.parent)
        print("Verified all 926 PoseX-CD frame checks.")


if __name__ == "__main__":
    main()

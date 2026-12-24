"""Astex sensitivity analysis. Select the largest numbered ligand without reading the query pose."""

import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path, PurePosixPath
import re
from tempfile import TemporaryDirectory
import tarfile

from .cpu.audit import require
from .run import digest

PANEL = "astex-sites"
FILENAME = "original/astex-sites.csv"
COLUMNS = ("target", "original_atoms", "selected", "selected_atoms", "bounds", "box_sha256")


def choose(sizes):
    """Larger heavy atom count wins. Break ties by numeric filename."""
    return min(sizes, key=lambda n: (-sizes[n], n))


def selection(archive):
    from .original.astex import marker_molecule
    from .original.common import heavy_points, marker_box, source_hash

    source_hash(archive, "astex_non_native_set.tar.gz")
    sites = {}
    with tarfile.open(archive, "r|gz") as stream:
        for member in stream:
            parts = PurePosixPath(member.name).parts
            if not member.isfile() or len(parts) != 4 or parts[0] != "astex_non_native_set":
                continue
            _, group, receptor, name = parts
            match = re.fullmatch(r"ligand(\d+)\.pdb", name)
            if not match:
                continue
            key, number = group.upper() + "_" + receptor.upper(), int(match[1])
            markers = sites.setdefault(key, {})
            require(number not in markers, f"Duplicate site marker in {key}")
            markers[number] = marker_molecule(stream.extractfile(member).read())

    with (Path(__file__).resolve().parents[1] / "datasets/original/astex.csv").open() as stream:
        expected = {r["query"] + "_" + r["receptor"] for r in csv.DictReader(stream) if r["site"] == "1"}
    require(sites.keys() == expected, "Numbered markers do not match the occupied receptor set")
    for key, markers in sorted(sites.items()):
        sizes = {n: mol.GetNumAtoms() for n, mol in markers.items()}
        winner = choose(sizes)
        if winner == 1:
            continue
        bounds = marker_box(heavy_points(markers[winner]))
        yield dict(target=key, original_atoms=sizes[1], selected=f"ligand{winner:03d}.pdb",
                   selected_atoms=sizes[winner], bounds=bounds.decode(), box_sha256=sha256(bounds).hexdigest())


def roster(data):
    """Load only the 16 changes. All other cases retain the primary box."""
    with (data / FILENAME).open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    keys = [r["target"] for r in rows]
    require(len(rows) == 16 and sorted(set(keys)) == keys, "Unexpected alternate site roster")
    for row in rows:
        require(tuple(row) == COLUMNS and int(row["selected_atoms"]) > int(row["original_atoms"]) > 0,
                f"Invalid marker replacement for {row['target']}")
        require(sha256(row["bounds"].encode()).hexdigest() == row["box_sha256"], "Alternate box changed")
    return rows


def stage(archive, inputs, output):
    from .evaluate import validate_roster
    from .fingerprints import DATA
    from shutil import copyfile

    if output.exists():
        raise ValueError("Use a new directory for alternate sites")
    validate_roster(inputs, "astex")
    if not json.loads((inputs / "panel.json").read_text()).get("repaired"):
        raise ValueError("Use the current, repaired Astex panel")
    rows = roster(DATA)
    actual = [{k: str(v) for k, v in row.items()} for row in selection(archive)]
    require(actual == rows, "New sites differ from the registered list")
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as scratch:
        directory = Path(scratch) / "staged"
        for row in rows:
            key = row["target"]
            dest = directory / "inputs" / key
            dest.mkdir(parents=True)
            for name in ("protein.pdb", "query.sdf"):
                copyfile(inputs / "inputs" / key / name, dest / name)
            (dest / "box.json").write_text(row["bounds"])
        (directory / "roster.csv").write_text("target,status\n" + "".join(
            f"{row['target']},included\n" for row in rows))
        files = {p.relative_to(directory).as_posix(): digest(p) for p in sorted(directory.rglob("*")) if p.is_file()}
        settings = {"panel": PANEL, "preparation": "standard", "sha256": files}
        (directory / "panel.json").write_text(json.dumps(settings, indent=2) + "\n")
        validate_roster(directory, PANEL)
        directory.rename(output)
    print(f"Verified and staged {len(rows)} alternative Astex boxes")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", required=True, type=Path)
    parser.add_argument("--inputs", required=True, type=Path, help="The staged primary Astex panel")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    stage(args.archive, args.inputs, args.output)


if __name__ == "__main__":
    main()

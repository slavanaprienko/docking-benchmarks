"""Replay case selection from frozen metadata, without downloading files or reading predictions."""

import argparse
from contextlib import redirect_stdout
from hashlib import sha256
from io import StringIO
import json
from pathlib import Path
from shutil import copyfile, copytree
from tempfile import TemporaryDirectory

from .cpu import wierbowski
from .independent import expand_roster
from .tide.roster import verify_original

DATA = Path(__file__).resolve().parents[1] / "datasets"


def compare(expected, generated, files):
    for old, new in files.items():
        if (expected / old).read_bytes() != (generated / new).read_bytes():
            raise ValueError(f"Reconstructed {old} differs in {expected.name}")


def posex(output):
    source = DATA / "added/posex"
    with redirect_stdout(StringIO()):
        expand_roster.main(["--registration", str(source / "registration.json"),
                            "--current-roster", str(source / "original-roster.json"), "--output", str(output)])
    files = {f: f for f in ("candidates.json", "primary-candidates.json", "benchmark-endpoints.json",
                            "training-endpoints.json")}
    files.update({"registration-ledger.json": "ledger.json", "selection.json": "summary.json"})
    compare(source, output, files)


def tide(output):
    from .tide import expand_inventory

    base, source = DATA / "original/tide", DATA / "added/tide"
    verify_original(base)
    output.mkdir()
    copyfile(source / "pdbe-2025plus.json", output / "pdbe-2025plus.json")
    copytree(source / "rcsb-metadata", output / "rcsb-metadata")
    # Tide used the exclusion list before the additional historical panels were incorporated.
    groups = json.loads((DATA / "added/posex/benchmark-endpoints.json").read_text())
    exclusions = output / "exclusions.json"
    exclusions.write_text(json.dumps({k: v for k, v in groups.items() if not k.startswith("legacy_")}))
    with redirect_stdout(StringIO()):
        expand_inventory.main(["--inventory", str(base / "inventory.tsv"), "--output", str(output),
                               "--exclusions", str(exclusions), "--offline",
                               "--exclusions", str(DATA / "added/posex/training-endpoints.json")])
    for line in (source / "metadata-manifest.sha256").read_text().splitlines():
        expected, name = line.split("  ", 1)
        if any(sha256((root / name).read_bytes()).hexdigest() != expected for root in (source, output)):
            raise ValueError(f"Reconstructed Tide metadata differs for {name}")


def pairs(pair_list, output):
    with redirect_stdout(StringIO()):
        wierbowski.select(argparse.Namespace(pairs=pair_list, original=DATA / "original/subset.csv",
                                             count=178, output=output))
    compare(DATA / "added/wierbowski", output,
            {f: f for f in ("candidates.csv", "excluded-endpoints.txt", "selection.json")})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pairs", type=Path, help="Also check Wierbowski using the published input pairs file")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        target = Path(directory)
        posex(target / "posex")
        print("Verified PoseX-CD selection and exclusions (504 candidates).")
        tide(target / "tide")
        print("Verified Tide selections, exclusions and metadata (48 original and 121 added candidates).")
        if args.pairs:
            pairs(args.pairs, target / "wierbowski")
            print("Verified Wierbowski selection and exclusions (2,708 candidates).")
        else:
            print("Skipped Wierbowski. Supply --pairs sources/ds_cd_input_pairs.txt to check it.")


if __name__ == "__main__":
    main()

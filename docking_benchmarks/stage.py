"""Create a minimal CPU input tree from a verified panel, separate from evaluation data."""

import argparse
import csv
import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

from .evaluate import PANELS, validate_roster
from .fingerprints import ENGINE_FILES
from .run import digest


def stage(root, panel, output, case=None, repairs=None):
    rows = validate_roster(root, panel, case, require_marker=True)
    replacements = set()
    if repairs:
        if panel not in ("astex", "wierbowski-added"):
            raise ValueError(f"No input repairs for {panel}")
        replacements = {r["target"] for r in validate_roster(repairs, "repairs", require_marker=True)}
        for row in rows:
            if row["target"] in replacements:
                row["status"] = "included"
    if output.exists():
        raise ValueError("Use an empty destination path that does not already exist")
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as tmp:
        dest = Path(tmp) / "staged"
        dest.mkdir()
        manifest = {}
        with (dest / "roster.csv").open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(("target", "status"))
            for row in rows:
                key = row["target"]
                writer.writerow((key, row["status"]))
                if row["status"] != "included":
                    continue
                relative = Path("inputs") / key
                (dest / relative).mkdir(parents=True)
                for name in ENGINE_FILES:
                    path = relative / name
                    source = repairs if key in replacements else root
                    shutil.copyfile(source / path, dest / path)
                    manifest[path.as_posix()] = digest(dest / path)
        manifest["roster.csv"] = digest(dest / "roster.csv")
        settings = {"panel": panel, "preparation": "posex" if panel.startswith("posex") else "standard",
                    "sha256": manifest}
        if repairs:
            settings["repaired"] = True
        (dest / "panel.json").write_text(json.dumps(settings, indent=2) + "\n")
        validate_roster(dest, panel, case)
        dest.rename(output)
    return len(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", choices=PANELS)
    parser.add_argument("root", type=Path, help="Directory with prepared inputs/ and roster.csv")
    parser.add_argument("output", type=Path, help="New input-only directory for all five CPU methods")
    parser.add_argument("--case", help="Stage one registered case for a smoke test")
    parser.add_argument("--repairs", type=Path, help="Apply verified input repairs when staging Astex or added Wierbowski")
    args = parser.parse_args()
    n = stage(args.root, args.panel, args.output, args.case, args.repairs)
    print(f"Verified and staged {n} cases in {args.output}")


if __name__ == "__main__":
    main()

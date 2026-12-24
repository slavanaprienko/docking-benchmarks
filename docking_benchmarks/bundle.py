"""Make an input-only archive for the CPU host, with no evaluator or result files."""

import argparse
from gzip import GzipFile
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import tarfile
from tempfile import TemporaryDirectory

from .companions import PANELS as COMPANIONS
from .cpu.audit import require
from .evaluate import validate_roster
from .fingerprints import ENGINE_FILES, hashes
from .run import SUITE, digest
from .sites import PANEL as SITES

ROOT = Path(__file__).resolve().parents[1]
PANELS = (*SUITE, *COMPANIONS, SITES)
TOOLS = (
    "benchmark.sh",
    "docking_benchmarks/__init__.py", "docking_benchmarks/run.py",
    "docking_benchmarks/cpu/__init__.py", "docking_benchmarks/cpu/launch.py",
    "docking_benchmarks/cpu/pdbqt.py", "docking_benchmarks/cpu/bootstrap.sh",
    "environments/preparation-linux-64.txt", "environments/comparators-linux-64.txt",
    "environments/scoring-linux-64.txt",
)


def files(inputs, panel):
    """List only registered data files. Never recurse into a preparation directory."""
    source = inputs / panel
    rows = validate_roster(source, panel)
    require(all(row["status"] == "included" for row in rows), "Prepare the repaired primary panels first")
    repaired = panel in ("astex", "wierbowski-added")
    pins = hashes(panel)
    if repaired:
        pins.update(hashes("repairs"))
    inventory = {}
    roster = b"target,status\n" + b"".join(f"{row['target']},included\n".encode() for row in rows)
    require((source / "roster.csv").read_bytes() == roster, f"Changed case order or fields in {panel}")
    base = f"work/inputs/{panel}/"
    yield base + "roster.csv", roster
    inventory["roster.csv"] = sha256(roster).hexdigest()
    for row in rows:
        key = row["target"]
        for name in ENGINE_FILES:
            file = f"inputs/{key}/{name}"
            path = source / file
            require(not path.is_symlink(), f"Unexpected link at {file}")
            data = path.read_bytes()
            require(sha256(data).hexdigest() == pins[file], f"Unexpected input at {file}")
            inventory[file] = pins[file]
            yield base + file, data
    settings = dict(panel=panel, preparation="posex" if panel.startswith("posex") else "standard",
                    sha256=inventory)
    if repaired:
        settings["repaired"] = True
    require(json.loads((source / "panel.json").read_bytes()) == settings, f"Changed panel metadata for {panel}")
    yield base + "panel.json", (json.dumps(settings, indent=2, sort_keys=True) + "\n").encode()


def build(inputs, panels, output):
    require(panels and len(set(panels)) == len(panels) and set(panels) <= set(PANELS),
            "Expected distinct registered panels")
    if output.exists():
        raise FileExistsError(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as tmp:
        archive = Path(tmp) / "worker.tar.gz"
        with archive.open("wb") as file, \
                GzipFile(filename="", fileobj=file, mode="wb", mtime=0, compresslevel=3) as stream, \
                tarfile.open(fileobj=stream, mode="w|") as tar:
            checks = []

            def add(name, data):
                entry = tarfile.TarInfo(name)
                entry.size = len(data)
                entry.mode = 0o444
                tar.addfile(entry, BytesIO(data))
                checks.append(f"{sha256(data).hexdigest()}  {name}\n")

            for name in TOOLS:
                add(name, (ROOT / name).read_bytes())
            for panel in panels:
                for name, data in files(inputs, panel):
                    add(name, data)
            add("WORKER.sha256", "".join(checks).encode())
        output.hardlink_to(archive)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panels", nargs="+", choices=PANELS)
    parser.add_argument("--inputs", type=Path, default=Path("work/inputs"))
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    build(args.inputs, args.panels, args.output)
    print(digest(args.output), args.output, sep="  ")


if __name__ == "__main__":
    main()

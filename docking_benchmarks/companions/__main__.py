"""Recreate a companion roster and verify the complete selection and file hashes."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from . import COORDS, DATA, FILES, PANELS, SITES


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


class Writer:
    def __init__(self, panel, path):
        self.panel = panel
        self.path = path
        self.decisions = {}
        self.included = {}

    def record(self, source, case, reason):
        if source in self.decisions:
            raise ValueError(f"Repeated decision for {source}")
        self.decisions[source] = dict(source=source, target=case, reason=reason)

    def skip(self, source, reason):
        self.record(source, "", reason)

    def add(self, source, key, files, truth, **metadata):
        if key in self.included or not key or Path(key).name != key or key in {".", ".."}:
            raise ValueError(f"Duplicate or invalid target {key}")
        if set(files) != set(FILES) or not all(files.values()) or not truth:
            raise ValueError(f"Missing input or reference for {key}")
        self.record(source, key, "included")
        row = dict(target=key, status="included", source=source, site=SITES[self.panel], group="")
        row.update(metadata)
        center, size = json.loads(files["box.json"])
        row.update(zip(COORDS, center + size, strict=True))
        for name, content in [*files.items(), ("truth.sdf", truth)]:
            directory = "answers" if name == "truth.sdf" else "inputs"
            path = self.path / directory / key / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(content)
            row[name + "_sha256"] = hashlib.sha256(content).hexdigest()
        self.included[key] = row

    def finish(self, register=None):
        if not all(r["group"] for r in self.included.values()):
            raise ValueError("Missing group identifiers")
        write_csv(self.path / "selection.csv", [self.decisions[k] for k in sorted(self.decisions)])
        write_csv(self.path / "roster.csv", [self.included[k] for k in sorted(self.included)])
        files = ["selection.csv", "roster.csv"]
        if register is None:
            for name in files:
                if (self.path / name).read_bytes() != (DATA / self.panel / name).read_bytes():
                    raise ValueError(f"{self.panel}/{name} differs from the registration. "
                                     "Check the pinned sources, environment and CPU architecture.")
        else:
            register.mkdir(parents=True, exist_ok=False)
            for name in files:
                (register / name).write_bytes((self.path / name).read_bytes())


def build(panel, sources, output, register=None):
    from rdkit import rdBase
    from . import redocking, reverse

    if rdBase.rdkitVersion != "2023.09.5":
        raise ValueError("Companion preparation requires RDKit 2023.09.5")
    if output.exists():
        raise ValueError("Use a new output directory")
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as tmp:
        path = Path(tmp) / "prepared"
        writer = Writer(panel, path)
        {"astex-reverse": reverse, "redocking": redocking}[panel].prepare(sources, writer)
        writer.finish(register)
        path.rename(output)
        return len(writer.included), len(writer.decisions)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", choices=PANELS)
    parser.add_argument("--sources", type=Path, default=Path("sources"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--register", type=Path, help="Write an independent new roster instead of verifying the shipped one")
    args = parser.parse_args()
    n, total = build(args.panel, args.sources, args.output, args.register)
    print(f"{args.panel}: {n} retained out of {total} candidate pairs")


if __name__ == "__main__":
    main()

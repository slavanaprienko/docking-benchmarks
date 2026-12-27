"""Standalone development reader. Copy this file and the intended ZIP to the model host.

No repository imports, molecular libraries, network requests, label lookup or auto-discovery.
"""

import hashlib
import json
import math
from pathlib import Path
import re
from zipfile import ZipFile

INPUTS = ("protein.pdb", "query.sdf", "box.json")
ID = re.compile(r"hw_[0-9a-f]{20}")
SHA = re.compile(r"[0-9a-f]{64}")


class PoseData:
    def __init__(self, path, *, kind=None):
        self.archive = ZipFile(path)
        try:
            self.manifest = json.loads(self.archive.read("index.json"))
            if set(self.manifest) != {"format", "role", "kind", "cases"}:
                raise ValueError("Unexpected metadata")
            self.kind = self.manifest["kind"]
            self.role = self.manifest["role"]
            if self.manifest["format"] != "headwaters/1" or (kind and self.kind != kind):
                raise ValueError("Unexpected package format or kind")
            allowed = {"train": {"training"}, "validation": {"inputs", "key"}, "test": {"inputs", "key"}}
            if self.kind not in allowed.get(self.role, set()):
                raise ValueError("Invalid role or payload")
            fields = {"training": (*INPUTS, "truth.sdf"), "inputs": INPUTS, "key": ("truth.sdf",)}
            self.files = fields[self.kind]
            self.rows = {}
            self.by_hash = {}
            members = {"index.json"}
            for row in self.manifest["cases"]:
                name = row["id"]
                metadata = {"task", "weight", "group", "source"} if self.kind != "inputs" else set()
                if set(row) != {"id", "files"} | metadata or set(row["files"]) != set(self.files):
                    raise ValueError(f"Unexpected metadata or payload for {name}")
                if not ID.fullmatch(name) or name in self.rows:
                    raise ValueError("Invalid or repeated identifier")
                if metadata and (
                    row["task"] not in ("redock", "cross")
                    or not math.isfinite(row["weight"])
                    or row["weight"] <= 0
                ):
                    raise ValueError("Invalid task or weight")
                self.rows[name] = row
                for field, sha in row["files"].items():
                    if not SHA.fullmatch(sha):
                        raise ValueError("Invalid file digest")
                    self.by_hash.setdefault(sha, field)
                    if self.by_hash[sha] != field:
                        raise ValueError("Identical file in more than one role")
                    members.add("files/" + sha)
            if (
                not self.rows
                or set(self.archive.namelist()) != members
                or len(self.archive.namelist()) != len(members)
            ):
                raise ValueError("Incomplete, repeated or unexpected ZIP member")
        except Exception:
            self.archive.close()
            raise

    def __len__(self):
        return len(self.rows)

    def __iter__(self):
        return iter(self.rows)

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.archive.close()

    def _read(self, sha):
        data = self.archive.read("files/" + sha)
        if hashlib.sha256(data).hexdigest() != sha:
            raise ValueError(f"Payload mismatch for {sha}")
        return data

    def read(self, case, filename):
        """Return the registered bytes. A validation or test input cannot supply a label."""
        return self._read(self.rows[case]["files"][filename])

    def verify(self):
        for sha in self.by_hash:
            self._read(sha)
        return len(self.rows)

    def fold(self, path, number):
        """Return (fit IDs, check IDs). Purged cases belong to neither list in this round."""
        import csv

        if self.kind != "training" or number not in range(1, 6):
            raise ValueError("Choose training fold 1 through 5")
        field = f"fold_{number}"
        with Path(path).open(newline="", encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
        names = [r["id"] for r in rows]
        if len(names) != len(self) or set(names) != self.rows.keys():
            raise ValueError("Wrong fold roster")
        if any(r[field] not in ("fit", "check", "purge") for r in rows):
            raise ValueError("Unknown fold label")
        fit, check = ([r["id"] for r in rows if r[field] == k] for k in ("fit", "check"))
        if (
            not fit
            or not check
            or {self.rows[k]["group"] for k in fit} & {self.rows[k]["group"] for k in check}
        ):
            raise ValueError("Invalid protein boundary")
        return fit, check

    def extract(self, case, new_folder, *, labels=False):
        """One isolated directory. Never overwrite a previous example."""
        if self.kind == "key" or (labels and self.kind != "training"):
            raise ValueError("Only a training bundle can export inputs together with labels")
        folder = Path(new_folder)
        folder.mkdir(parents=True, exist_ok=False)
        for filename in self.files if labels else INPUTS:
            (folder / filename).write_bytes(self.read(case, filename))
        return folder


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("package", type=Path)
    p.add_argument("--case")
    p.add_argument("--out", type=Path)
    p.add_argument("--labels", action="store_true")
    args = p.parse_args()
    with PoseData(args.package) as data:
        if args.out:
            name = args.case or next(iter(data))
            data.extract(name, args.out, labels=args.labels)
            print(name, args.out)
        else:
            print(data.role, data.kind, data.verify(), "verified cases")

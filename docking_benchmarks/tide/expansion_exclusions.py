"""Collect PDB endpoint exclusions from training and registered benchmark metadata."""

import csv
import json
from pathlib import Path
import re


def pdb(value):
    text = str(value).upper()
    if not re.fullmatch(r"[0-9][A-Z0-9]{3}", text):
        raise ValueError(f"Invalid PDB identifier {value!r}")
    return text


def prefix(value):
    return pdb(value[:4])


def table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def read(path):
    return json.loads(path.read_text())


def union(groups):
    return set().union(*groups.values())


def write_groups(path, groups):
    path.write_text(json.dumps({name: sorted(ids) for name, ids in sorted(groups.items())}, indent=2) + "\n")

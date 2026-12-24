"""Derive disjoint structure identifiers and group assignments from public metadata."""

import csv
from collections import defaultdict
import json

from ..fingerprints import DATA


def blocked_entries(registered, data=DATA):
    """Return the first applicable reason. Never read predictions or results."""
    blocked = {}

    def block(ids, reason):
        for code in ids:
            blocked.setdefault(code, reason)

    with (data / "original/cohorts.csv").open() as stream:
        for row in csv.DictReader(stream):
            if row["panel"] == "PoseBusters-v2":
                block([row["target"].split("_")[0]], "original redocking")
            elif row["panel"] == "Astex":
                block(row["target"].split("_"), "Astex endpoint")
    for row in registered:
        if row["panel"] == "cross":
            block([row["receptor_entry"], row["reference_entry"]], "PoseX cross-dock endpoint")
    for roster in ("original/subset.csv", "added/wierbowski/roster.csv", "original/tide/candidates.csv"):
        with (data / roster).open() as stream:
            for row in csv.DictReader(stream):
                block([row["receptor"], row["query"]], "other cross-dock endpoint")
    for row in json.loads((data / "added/tide/ledger.json").read_text()):
        block([row["donor"], row["query"]], "other cross-dock endpoint")
    block((data / "added/wierbowski/excluded-endpoints.txt").read_text().split(), "prior exclusion list")
    return blocked


def protein_groups(entries, rows):
    """Join shared accession or exact sequence tokens, including transitive links."""
    links = defaultdict(set)
    for row in rows:
        for chain in entries[row["receptor_entry"]]["proteins"]:
            for token in [*chain["uniprot"], chain["sequence_sha256"]]:
                if token:
                    links[token].add(row["key"])
    neighbors = defaultdict(set)
    for keys in links.values():
        for key in keys:
            neighbors[key].update(keys)
    groups = {}
    for key in sorted(row["key"] for row in rows):
        stack = [key]
        while stack:
            item = stack.pop()
            if item not in groups:
                groups[item] = key
                stack.extend(neighbors[item])
    return groups

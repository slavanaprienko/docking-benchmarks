"""Select the original Tide pairs by accession using only the public metadata inventory."""

import argparse
from collections import defaultdict
import csv
from hashlib import sha256
from io import StringIO
from pathlib import Path
import sys


def candidates(inventory):
    groups = defaultdict(list)
    with inventory.open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            year = row["release_date"][:4]
            if year in ("2025", "2026") and row["protein_chain"] == "A" and row["candidate_ccds"] == "1":
                groups[row["uniprot"]].append(row)
    output = StringIO()
    writer = csv.writer(output, lineterminator="\n")
    writer.writerow("target receptor site released_a query ligand released_b".split())

    def priority(pair):
        return tuple((float(x["resolution"]), float(x["r_free"]), x["pdb"]) for x in pair)

    for key, group in sorted(groups.items()):
        first = [x for x in group if x["release_date"].startswith("2025")]
        later = [x for x in group if x["release_date"].startswith("2026")]
        pairs = [(a, b) for a in first for b in later if a["ccd"] != b["ccd"]]
        if pairs:
            a, b = min(pairs, key=priority)
            writer.writerow([key, a["pdb"], a["ccd"], a["release_date"], b["pdb"], b["ccd"], b["release_date"]])
    return output.getvalue()


def verify_original(directory):
    inventory = directory / "inventory.tsv"
    if sha256(inventory.read_bytes()).hexdigest() != "a4837237c3c5bc11c174aec18088042f37dc397622e3e182e082dcd498264706":
        raise ValueError("The original Tide inventory changed")
    if candidates(inventory).encode() != (directory / "candidates.csv").read_bytes():
        raise ValueError("The original Tide selection differs from the recorded candidate list")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inventory", type=Path, nargs="?", default=Path("datasets/original/tide/inventory.tsv"))
    sys.stdout.write(candidates(parser.parse_args().inventory))


if __name__ == "__main__":
    main()

"""Verify annual wwPDB metadata and the published receptor groups."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from hashlib import sha256
import json
from pathlib import Path

from ..cpu.audit import require
from ..fingerprints import DATA
from ..sources import ensure
from .structures import ENDPOINTS, FILES, PROTEINS, _rows, annotate, endpoints, status_rows, summary, verify

SNAPSHOT = "https://pdbsnapshots.s3.amazonaws.com/20260101/pub/pdb/data"
OBSOLETE = dict(url=f"{SNAPSHOT}/status/obsolete.dat",
                sha256="a9de9d6f9f9197eb6c0265d0e784a0a8533c2038b1563e0361e3d79751f923f1")


def retired(path):
    result = {}
    for line in path.read_text().splitlines():
        fields = line.split()
        if fields and fields[0] == "OBSLTE":
            date = datetime.strptime(fields[1], "%d-%b-%y").date().isoformat()
            result[fields[2]] = (date, " ".join(fields[3:]))
    return result


def extract(path, accession):
    """Read polymer types, canonical sequences and cross-references from a frozen mmCIF."""
    import gemmi

    block = gemmi.cif.read(str(path)).sole_block()
    require(block.name.upper() == accession, f"Wrong entry in {path.name}")
    links = defaultdict(set)
    for entity, name, ref in block.find("_struct_ref.", ["entity_id", "db_name", "pdbx_db_accession"]):
        if gemmi.cif.as_string(name) == "UNP":
            value = gemmi.cif.as_string(ref).strip()
            if value:
                links[entity].add(value)
    items = []
    for entity, kind, value in block.find("_entity_poly.", ["entity_id", "type", "pdbx_seq_one_letter_code_can"]):
        if gemmi.cif.as_string(kind) not in ("polypeptide(L)", "polypeptide(D)"):
            continue
        sequence = "".join(gemmi.cif.as_string(value).upper().split())
        require(sequence.isalpha() and sequence.isascii(), f"No canonical polymer sequence for {accession}/{entity}")
        items.append({"entity": entity, "length": len(sequence),
                      "sequence_sha256": sha256(sequence.encode()).hexdigest(),
                      "uniprot": sorted(links[entity])})
    require(items, f"No polypeptide record for {accession}")
    return items


def audit(sources, fetch, jobs):
    import gemmi

    require(gemmi.__version__ == "0.7.5", "Use the pinned preparation environment")
    index = sources / "obsolete.dat"
    ensure(index, OBSOLETE, fetch=fetch)
    obsolete = retired(index)
    require(annotate(list(status_rows(endpoints(DATA), obsolete)), DATA) == _rows(DATA / FILES / ENDPOINTS),
            "Mismatch with the list of retired PDB entries")

    def check(item):
        code, record = item
        tree = "obsolete" if code in obsolete else "divided"
        name = code.lower()
        filename = f"{name}.cif.gz"
        url = f"{SNAPSHOT}/structures/{tree}/mmCIF/{name[1:3]}/{filename}"
        path = sources / filename
        ensure(path, {"url": url, "sha256": record["sha256"]}, fetch=fetch)
        require(extract(path, code) == record["proteins"], f"Protein metadata mismatch for {code}")

    entries = json.loads((DATA / FILES / PROTEINS).read_text())
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for _ in pool.map(check, entries.items()):
            pass
    print(f"Verified the retirement list and {len(entries)} mmCIF records.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, help="Check the original metadata in this local directory")
    parser.add_argument("--fetch", action="store_true", help="Download missing public metadata from the 2026 snapshot")
    parser.add_argument("--jobs", type=int, choices=range(1, 5), default=2)
    args = parser.parse_args()
    print(json.dumps(summary(*verify()), indent=2))
    if args.sources or args.fetch:
        audit(args.sources or Path("sources/metadata"), args.fetch, args.jobs)


if __name__ == "__main__":
    main()

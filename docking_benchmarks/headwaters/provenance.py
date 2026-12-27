"""Trace every attempted PDB preparation back to two exact source files."""

import argparse
import gzip
from hashlib import sha256
from pathlib import Path

from .acquire import CCD_URL, PDB_URL
from .common import digest, index, records, require, write_json, write_rows


def register(atlas, raw, out):
    candidates = index(records(atlas / "candidates.jsonl.gz"), "pdb")
    prepared = index(records(atlas / "structures.jsonl.gz"), "pdb")
    require(candidates.keys() == prepared.keys(), "Incomplete preparation")
    codes = sorted({r["ccd"] for r in candidates.values()})
    definitions = {c: digest(raw / "components" / f"{c}.cif") for c in codes}
    rows = []
    for name, c in sorted(candidates.items()):
        source = raw / "structures" / f"{name}.cif.gz"
        raw_hash = digest(source)
        with gzip.open(source) as stream:
            content = sha256(stream.read()).hexdigest()
        row = dict(
            pdb=name,
            ccd=c["ccd"],
            source_sha256=raw_hash,
            mmcif_sha256=content,
            ccd_sha256=definitions[c["ccd"]],
        )
        if prepared[name]["status"] == "pass":
            for k in ("source_sha256", "ccd_sha256"):
                require(prepared[name][k] == row[k], f"Source changed for {name}")
        rows.append(row)
    write_rows(out / "sources.jsonl.gz", rows)
    write_json(
        out / "sources.json",
        dict(
            structures=len(rows),
            components=len(codes),
            mmcif=PDB_URL,
            dictionary=CCD_URL,
            dictionary_sha256=digest(raw / "components.cif.gz"),
        ),
    )
    print("Recorded", len(rows), "structures and", len(codes), "definitions")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for k in ("atlas", "raw", "output"):
        cli.add_argument(k, type=Path)
    a = cli.parse_args()
    register(a.atlas, a.raw, a.output)

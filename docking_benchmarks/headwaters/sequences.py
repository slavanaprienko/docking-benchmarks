"""Screen direct alignments as well as the clusters from the public sequence index."""

from collections import defaultdict
from itertools import combinations
import argparse
import gzip
from pathlib import Path
import subprocess

from .common import digest, endpoints, panels, records, require, write_json, write_rows

SEQRES_URL = "https://files.wwpdb.org/pub/pdb/derived_data/pdb_seqres.txt.gz"
SEQRES_SHA256 = "59e740562b7f3a2f6e77dd05fbc1acd143b281b3ad592d89360192443326aace"


def sequences(path, codes):
    seqs = defaultdict(set)
    with gzip.open(path, "rt", encoding="latin1") as stream:
        for line in stream:
            require(line.startswith(">"), "Expected an unwrapped SEQRES record")
            seq = next(stream).strip().upper()
            pdb = line[1:5].upper()
            if pdb in codes and "mol:protein" in line and len(seq) >= 30:
                seqs[seq].add(pdb)
    return {s: sorted(ids) for s, ids in seqs.items()}


def related(matches, length, qspan, tspan, qlen, tlen):
    if length < 30:
        return False
    covered = 5 * (qspan if qlen <= tlen else tspan) >= 4 * min(qlen, tlen)
    return (10 * matches >= 3 * length and covered) or (
        20 * matches >= 9 * length and min(qspan, tspan) >= 100
    )


def parse(owners, path):
    pairs, seen = {}, set()

    def add(a, b, vals):
        if a != b:
            pair = tuple(sorted((a, b)))
            pairs[pair] = max(pairs.get(pair, ()), vals)

    for name, (seq, ids) in owners.items():
        for i, j in combinations(ids, 2):
            add(i, j, (len(seq),) * 6)
    with path.open() as stream:
        for line in stream:
            q, t, *values = line.split()
            n, length, qs, qe, ts, te, qlen, tlen = map(int, values)
            if q == t:
                seen.add(q)
                continue
            vals = n, length, qe - qs + 1, te - ts + 1, qlen, tlen
            if related(*vals):
                for a in owners[q][1]:
                    for b in owners[t][1]:
                        add(a, b, vals)
    require(len(seen) >= 0.99 * len(owners), "Unexpected sequence alignment coverage")
    return [dict(left=p, right=q, match=list(v)) for (p, q), v in sorted(pairs.items())]


def run(source, inventory, work, out, tool, threads):
    require(digest(source) == SEQRES_SHA256, "SEQRES snapshot differs")
    codes = {r["pdb"] for r in records(inventory)}
    codes.update(set().union(*map(endpoints, panels())))
    seqs = sequences(source, codes)
    mapped = set().union(*seqs.values())
    print(len(seqs), "unique protein sequences,", len(mapped), "mapped entries", flush=True)
    work.mkdir(parents=True)
    owners = {f"p{i:06d}": (seq, ids) for i, (seq, ids) in enumerate(sorted(seqs.items()))}
    fasta = work / "unique.fasta"
    fasta.write_text("".join(f">{n}\n{seq}\n" for n, (seq, _) in owners.items()))
    path = work / "hits.tsv"
    subprocess.run(
        [
            tool,
            "easy-search",
            fasta,
            fasta,
            path,
            work / "tmp",
            "--format-output",
            "query,target,nident,alnlen,qstart,qend,tstart,tend,qlen,tlen",
            "--threads",
            str(threads),
            "--prefilter-mode",
            "2",
            "--max-seqs",
            str(len(seqs)),
            "--alignment-mode",
            "3",
            "-e",
            "0.001",
            "-v",
            "1",
        ],
        check=True,
    )
    links = parse(owners, path)
    write_rows(out / "sequence-links.jsonl.gz", links)
    write_json(
        out / "sequences.json",
        dict(
            unique=len(seqs),
            unmapped=sorted(codes - mapped),
            mapped=len(mapped),
            links=len(links),
            source=SEQRES_URL,
            sha256=SEQRES_SHA256,
        ),
    )
    print(f"Found {len(links)} direct sequence links")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("seqres", "inventory", "work", "output"):
        p.add_argument(k, type=Path)
    p.add_argument("--mmseqs", default="mmseqs")
    p.add_argument("--threads", type=int, default=1)
    a = p.parse_args()
    run(a.seqres, a.inventory, a.work, a.output, a.mmseqs, a.threads)

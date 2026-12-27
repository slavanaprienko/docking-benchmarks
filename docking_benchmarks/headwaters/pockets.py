"""Audit the structure of the site using only the prepared protein and box center."""

from collections import Counter
import argparse
import json
from pathlib import Path
import subprocess

from .common import (
    COMPANION,
    digest,
    key,
    panels,
    records,
    require,
    write_json,
    write_rows,
)

RADIUS = 10.0


def chains(protein, center):
    """Backbone coordinates in integer milliangstroms, grouped by protein chain."""
    import gemmi
    import numpy as np

    s = gemmi.read_pdb_string(protein)[0]
    for c in s:
        aa, sites, xyz = [], [], []
        for r in c:
            if len(r.name) != 3 or not gemmi.find_tabulated_residue(r.name).is_amino_acid():
                continue
            atoms = {a.name: list(a.pos) for a in r if a.name in ("N", "CA", "C", "O")}
            if len(atoms) < 4:
                continue
            pos = np.array([atoms[k] for k in ("N", "CA", "C", "O")])
            if np.linalg.norm(pos[1] - center) <= RADIUS:
                sites.append(len(aa))
            aa.append(r.name)
            xyz.append(np.rint(pos * 1000).astype(int).tolist())
        if len(sites) >= 4 and len(aa) >= 30:
            yield dict(aa=aa, xyz=xyz, site=sites)


def benchmark_backbones(inputs, companions, output):
    from .screen import benchmark_hashes

    lookup = benchmark_hashes()
    seen = set()

    def scan():
        for r in panels():
            p, case = r["panel"], r["case"]
            name = f"inputs/{case}/protein.pdb"
            path = (companions if p in COMPANION else inputs) / p / name
            require(
                digest(path.parent / "box.json") == lookup[p][f"inputs/{case}/box.json"],
                f"Changed box {p}/{case}",
            )
            center = json.loads((path.parent / "box.json").read_bytes())[0]
            sha = lookup[p][name]
            ident = (r["receptor"], sha, tuple(round(x, 4) for x in center))
            require(digest(path) == sha, f"Changed protein {p}/{case}")
            if ident in seen:
                continue
            seen.add(ident)
            yield dict(
                pdb=r["receptor"], case=f"{p}/{case}", chains=list(chains(path.read_bytes(), center))
            )

    write_rows(output, scan())
    print(f"Extracted {len(seen)} distinct registered input sites")


def pdb(backbone):
    for j, (res, atoms) in enumerate(zip(backbone["aa"], backbone["xyz"]), 1):
        for k, (atom, pos) in enumerate(zip(("N", "CA", "C", "O"), atoms), 1):
            x, y, z = (v / 1000 for v in pos)
            yield (
                f"ATOM  {4 * (j - 1) + k:5d} {(' ' + atom):4s} {res:>3s} A{j:4d}    "
                f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {atom[0]:>2s}  \n"
            )
    yield "END\n"


def extract(backbones, source):
    yield from records(backbones)
    for row in records(source / "structures.jsonl.gz"):
        if row["status"] != "pass":
            continue
        p = row["pdb"]
        a = source / p
        profile = json.loads((a / "profile.json").read_bytes())
        import numpy as np

        xyz = np.array(profile["heavy"])
        center = (xyz.min(0) + xyz.max(0)) / 2
        yield dict(pdb=p, case=p, chains=list(chains((a / "protein.pdb").read_bytes(), center)))


def align(first, second, qstart, tstart, qseq, tseq):
    import numpy as np

    require(len(qseq) == len(tseq), "Malformed structural alignment")
    q, t = int(qstart) - 1, int(tstart) - 1
    left, right = set(first["site"]), set(second["site"])
    coords, same = [], 0
    for a, b in zip(qseq, tseq):
        if a != "-" and b != "-" and q in left and t in right:
            same += first["aa"][q] == second["aa"][t]
            coords.append((first["xyz"][q][1], second["xyz"][t][1]))
        q += a != "-"
        t += b != "-"
    n = len(coords)
    shorter = min(len(left), len(right))
    if n < 8 or 5 * n < 3 * shorter:
        return None
    x, y = (np.array(c, dtype=float) / 1000 for c in zip(*coords))
    x -= x.mean(0)
    y -= y.mean(0)
    u, _, v = np.linalg.svd(x.T @ y)
    rot = u @ np.diag([1, 1, np.sign(np.linalg.det(u @ v))]) @ v
    rmsd = float(np.sqrt(((x @ rot - y) ** 2).sum() / n))
    if rmsd <= 2.0 and (2 * same >= shorter or (5 * n >= 4 * shorter and rmsd <= 1.5)):
        return dict(matches=n, shorter=shorter, identical=same, rmsd=round(rmsd, 4))
    return None


def comparisons(directory, items):
    ids = {}
    edges = {}
    seen = set()
    for name, row in sorted(items.items()):
        ids[name] = name
        ids[name + "_A"] = name
    with (directory / "alignments.tsv").open() as f:
        for line in f:
            q, t, iq, it, a, b = line.strip().split("\t")
            first, second = items[ids[q]], items[ids[t]]
            if q == t:
                seen.add(ids[q])
            pair = tuple(sorted((first["pdb"], second["pdb"])))
            if pair[0] == pair[1]:
                continue
            info = align(first, second, iq, it, a, b)
            if info:
                quality = (info["identical"], info["matches"], -info["rmsd"], -info["shorter"])
                if pair not in edges or quality > edges[pair][0]:
                    edges[pair] = (quality, info)
    require(len(seen) >= 0.99 * len(items), "Unexpected Foldseek query coverage")
    return [dict(left=p, right=q, **edges[p, q][1]) for p, q in sorted(edges)]


def run(backbones, source, work, output, tool, threads):
    folder = work / "chains"
    folder.mkdir(parents=True)
    items, seen, counts = {}, set(), Counter()
    for row in extract(backbones, source):
        counts[row["pdb"]] += len(row["chains"])
        for chain in row["chains"]:
            signature = key(row["pdb"], chain)
            if signature in seen:
                continue
            seen.add(signature)
            name = f"s{len(items):06d}"
            items[name] = dict(pdb=row["pdb"], **chain)
            (folder / (name + ".pdb")).write_text("".join(pdb(chain)))
    print(f"Searching {len(items)} pocket chains", flush=True)
    fields = "query,target,qstart,tstart,qaln,taln"
    subprocess.run(
        [
            tool,
            "easy-search",
            folder,
            folder,
            work / "alignments.tsv",
            work / "tmp",
            "--threads",
            str(threads),
            "--format-output",
            fields,
            "-s",
            "9.5",
            "--max-seqs",
            str(len(items)),
            "-e",
            "10",
            "-v",
            "1",
        ],
        check=True,
    )
    links = comparisons(work, items)
    write_rows(output / "pocket-links.jsonl.gz", links)
    write_json(output / "pockets.json", dict(chains=len(items), coverage=counts, links=len(links)))
    print(f"Found {len(links)} similar pocket pairs")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    s = p.add_subparsers(dest="action", required=True)
    extract_cmd = s.add_parser("extract")
    extract_cmd.add_argument("inputs", type=Path)
    extract_cmd.add_argument("companions", type=Path)
    extract_cmd.add_argument("backbones", type=Path)
    search = s.add_parser("search")
    for name in ("backbones", "source", "work", "output"):
        search.add_argument(name, type=Path)
    search.add_argument("--foldseek", default="foldseek")
    search.add_argument("--threads", type=int, default=1)
    args = p.parse_args()
    if args.action == "extract":
        benchmark_backbones(args.inputs, args.companions, args.backbones)
    else:
        run(args.backbones, args.source, args.work, args.output, args.foldseek, args.threads)

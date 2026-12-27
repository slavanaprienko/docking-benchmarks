"""Construct non-native labels by protein superposition. No docking scores are used."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import json
from pathlib import Path

from Bio import Align
from Bio.Align import substitution_matrices
import numpy as np
from scipy.spatial import cKDTree

from .chemistry import tani
from .common import digest, index, key, records, require, write_rows
from .structures import Rejected, check

MAX_REFERENCES = 24


def box(points):
    """Same convention as site.site_box. Only the receptor's ligand enters this function."""
    low, high = points.min(0), points.max(0)
    return [(low + high) / 2, np.maximum(20.0, high - low + 8.0)]


def fit(x, y):
    u, _, vt = np.linalg.svd((x - x.mean(0)).T @ (y - y.mean(0)))
    rotation = u @ np.diag([1.0, 1.0, np.sign(np.linalg.det(u @ vt))]) @ vt
    return rotation, y.mean(0) - x.mean(0) @ rotation


@lru_cache(maxsize=1)
def aligner():
    a = Align.PairwiseAligner()
    a.mode = "global"
    a.substitution_matrix = substitution_matrices.load("BLOSUM62")
    a.open_gap_score = -10
    a.extend_gap_score = -0.5
    return a


@lru_cache(maxsize=2048)
def corresponding(q, r):
    if q == r:
        return np.arange(len(q)), np.arange(len(q))
    aligned = aligner().align(q, r)[0]
    a, b = aligned.indices
    matches = [(i, j) for i, j in zip(a, b) if i >= 0 and j >= 0 and q[i] == r[j]]
    check(len(matches) >= 0.8 * min(len(q), len(r)), "sequence")
    return tuple(np.array(v) for v in zip(*matches))


@lru_cache(maxsize=192)
def profile(root, code):
    item = json.loads((root / code / "profile.json").read_bytes())
    x = np.array(item["backbone"])
    pts = np.array(item["heavy"])
    distances = cKDTree(pts).query(x[:, 1])[0]
    return item["sequence"], x, pts, distances <= 10.0


@lru_cache(maxsize=96)
def receptor_tree(path):
    return cKDTree(
        [
            (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            for line in path.read_text().splitlines()
            if line.startswith(("ATOM  ", "HETATM"))
        ]
    )


def transfer(q, r):
    seq1, x, truth, q_site = q
    seq2, y, marker, r_site = r
    qi, ri = corresponding(seq1, seq2)
    mask = q_site[qi] & r_site[ri]
    n = int(mask.sum())
    # Use matching backbone atoms only. The ligand never contributes a fit point.
    check(n >= 10 and n >= 0.60 * min(int(q_site.sum()), int(r_site.sum())), "site_coverage")
    a, b = x[qi[mask]], y[ri[mask]]
    keep = np.ones(n, dtype=bool)
    for _ in range(3):
        rot, shift = fit(a[keep].reshape(-1, 3), b[keep].reshape(-1, 3))
        errors = np.sum((a @ rot + shift - b) ** 2, axis=2).mean(1)
        next_keep = keep & (errors <= 2.5**2)
        if np.array_equal(keep, next_keep):
            break
        keep = next_keep
        check(keep.sum() >= max(8, 0.8 * n), "backbone_outliers")
    rot, shift = fit(a[keep].reshape(-1, 3), b[keep].reshape(-1, 3))
    rmsd = float(np.sqrt(np.sum((a[keep] @ rot + shift - b[keep]) ** 2, axis=2).mean()))
    check(rmsd <= 1.5, "backbone_rmsd")
    transform = np.vstack((rot, shift)).round(9)
    aligned = truth @ transform[:3] + transform[3]
    center, size = box(marker)
    gap = float(np.linalg.norm(aligned.mean(0) - marker.mean(0)))
    check(gap <= 6.0, "different_site")
    check(np.all(np.abs(aligned - center) <= size / 2 + 1.0), "outside_box")
    return aligned, dict(
        transform=transform.tolist(),
        fit=round(rmsd, 5),
        aligned=int(keep.sum()),
        matched=n,
        distance=round(gap, 4),
    )


def choose(q, candidates):
    """Visit each marker-similarity band before repeating a band."""
    bins = defaultdict(list)
    for r in candidates:
        band = min(3, int(r["similarity"] * 4))
        bins[band].append(r)
    for v in bins.values():
        v.sort(key=lambda r: key("diversity", q, r["receptor"]))
    ordered = []
    for i in range(max(map(len, bins.values()), default=0)):
        for band in sorted(bins, key=lambda b: key("band", q, b)):
            if i < len(bins[band]):
                ordered.append(bins[band][i])
    return ordered[:MAX_REFERENCES]


def query_group(task):
    src, q, family = task
    rows = []
    counts = Counter()
    graph = family[q]
    query = profile(src, q)
    for target, other in sorted(family.items()):
        if q == target:
            continue
        if graph["connectivity"] == other["connectivity"] or graph["parent"] == other["parent"]:
            counts["same_ligand"] += 1
            continue
        try:
            aligned, info = transfer(query, profile(src, target))
            closest = float(receptor_tree(src / target / "protein.pdb").query(aligned)[0].min())
            check(closest >= 1.2, "severe_overlap")
        except Rejected as e:
            counts[str(e)] += 1
            continue
        sim = tani(int(graph["fp"], 16), int(other["fp"], 16))
        rows.append(
            dict(query=q, receptor=target, closest=round(closest, 4), similarity=round(sim, 5), **info)
        )
    selected = choose(q, rows)
    counts["cap"] = len(rows) - len(selected)
    counts["selected"] = len(selected)
    require(sum(counts.values()) == len(family) - 1, "Incomplete alignment accounting")
    for rank, r in enumerate(selected):
        r["rank"] = rank
    return dict(query=q, counts=dict(counts)), selected


def jobs(atlas, src):
    items = index(records(atlas / "candidates.jsonl.gz"), "pdb")
    prepared = index(records(src / "structures.jsonl.gz"), "pdb")
    require(items.keys() == prepared.keys(), "Incomplete structure audit")
    groups = defaultdict(dict)
    for p, info in prepared.items():
        if info["status"] != "pass":
            continue
        for f in ("protein.pdb", "native.sdf", "profile.json"):
            require(digest(src / p / f) == info["files"][f], f"Changed {p} {f}")
        groups[items[p]["accession"]][p] = info["chemistry"]
    for k, group in sorted(groups.items(), key=lambda t: (-len(t[1]), t[0])):
        for p in sorted(group):
            yield src, p, group


def run(atlas, src, output, workers):
    reports, links, counts = [], [], Counter()
    with ProcessPoolExecutor(workers) as pool:
        for log, rows in pool.map(query_group, jobs(atlas, src), chunksize=3):
            reports.append(log)
            links.extend(rows)
            counts.update(log["counts"])
            if len(reports) % 250 == 0:
                print(len(reports), "queries,", len(links), "cross-docks", flush=True)
    write_rows(output / "alignment.jsonl.gz", sorted(reports, key=lambda r: r["query"]))
    write_rows(output / "projections.jsonl.gz", sorted(links, key=lambda r: (r["query"], r["rank"])))
    print(counts)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("atlas", "source", "output"):
        p.add_argument(name, type=Path)
    p.add_argument("--workers", type=int, default=1)
    a = p.parse_args()
    run(a.atlas, a.source, a.output, a.workers)

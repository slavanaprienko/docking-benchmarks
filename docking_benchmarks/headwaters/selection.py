"""Freeze cross-docks and separate known-site redocking controls for each role."""

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path

from .common import ADDED, ROLES, index, key, panels, records, require, write_json, write_rows, write_table
from .partition import NAMESPACE, partition
from . import folds


def sample(role, group, source, q, p, inputs, truth, kind, meta, rank):
    # Model-facing keys reveal neither deposition IDs nor the task.
    id_ = "hw_" + key(NAMESPACE, q, p)[:20]
    return dict(
        id=id_,
        role=role,
        task=kind,
        source=source,
        group=group,
        query=meta["reference"],
        receptor=meta["receptor"],
        ligand=meta.get("ccd", ""),
        query_unit=q,
        receptor_unit=p,
        rank=rank,
        input_sha256=key(*inputs),
        truth_sha256=truth,
    )


def inputs(resources, q, p):
    rec, mol = (resources[i]["files"] for i in (p, q))
    return rec["protein.pdb"], mol["query.sdf"], rec["box.json"]


def roster(root, allocated):
    resources = index(records(root / "resources.jsonl.gz"), "id")
    pdb = index(records(root / "candidates.jsonl.gz"), "pdb")
    old = {f"{r['panel']}/{r['case']}": r for r in panels() if r["panel"] in ADDED}
    checks = {}
    for row in records(root / "projected-checks.jsonl.gz"):
        pair = row["query"], row["receptor"]
        require(pair not in checks, "Repeated projection assessment")
        checks[pair] = row
    counts = Counter()
    candidates, cases = [], []
    for q, (role, group) in sorted(allocated.items()):
        truth = resources[q]["native"]
        if q in old:
            require(role == "train", "Historical extension outside training")
            source, kind, meta = old[q]["panel"], "cross", old[q]
        else:
            meta = dict(reference=q, receptor=q, ccd=pdb[q]["ccd"])
            source, kind = "pdb", "redock"
        candidates.append(sample(role, group, source, q, q, inputs(resources, q, q), truth, kind, meta, 0))
    ranks = Counter()
    for a in records(root / "projections.jsonl.gz"):
        q, p = a["query"], a["receptor"]
        score = checks.pop((q, p))
        require(q != p and pdb[q]["accession"] == pdb[p]["accession"], "Incorrect transfer target")
        require(a["rank"] == ranks[q] < 24, "Projection order or limit differs")
        ranks[q] += 1
        if p not in allocated or q not in allocated:
            counts["excluded_endpoint"] += 1
            continue
        require(allocated[q] == allocated[p], "A protein crossed partitions")
        if score["failed"]:
            counts["invalid_projection"] += 1
            continue
        role, group = allocated[q]
        meta = dict(reference=q, receptor=p, ccd=pdb[q]["ccd"])
        candidates.append(
            sample(
                role, group, "pdb", q, p, inputs(resources, q, p), score["truth"], "cross", meta, a["rank"]
            )
        )
    require(not checks, "Unmatched projection assessments")
    # The main task takes precedence over a control if all three inputs are identical.
    seen = {}
    per_query = Counter()
    for r in sorted(candidates, key=lambda r: (r["task"], r["rank"], r["id"])):
        sig = r["input_sha256"]
        if sig in seen:
            require(seen[sig] == r["role"], "Repeated input across roles")
            counts["duplicate_triples"] += 1
            continue
        unit = r["query_unit"], r["task"]
        if r["role"] != "train" and per_query[unit] >= 3:
            counts["evaluation_cap"] += 1
            continue
        per_query[unit] += 1
        seen[sig] = r["role"]
        cases.append(r)
    index(cases, "id")
    return sorted(cases, key=lambda r: r["id"]), dict(counts)


def weights(rows):
    """Equal mass per task, protein group and query molecule within the group."""
    group_queries, task_groups = defaultdict(set), defaultdict(set)
    freq = Counter()
    for r in rows:
        t, g, q = r["task"], r["group"], r["query_unit"]
        task_groups[t].add(g)
        group_queries[t, g].add(q)
        freq[t, g, q] += 1
    out = {}
    for r in rows:
        t, g, q = r["task"], r["group"], r["query_unit"]
        out[r["id"]] = 1 / (
            len(task_groups) * len(task_groups[t]) * len(group_queries[t, g]) * freq[t, g, q]
        )
    return out


def counts(cases):
    def count(field):
        return len({r[field] for r in cases})

    return dict(
        cases=len(cases),
        groups=count("group"),
        queries=count("query"),
        receptors=count("receptor"),
        structures=len({r[k] for r in cases for k in ("query", "receptor")}),
        by_source=dict(Counter(r["source"] for r in cases)),
        largest_group=max(Counter(r["group"] for r in cases).values(), default=0),
    )


def selected(root, out):
    assignments, log = partition(root)
    rows, excluded = roster(root, assignments)
    write_rows(out / "decisions.jsonl.gz", log)
    result = {}
    for role in ROLES:
        subset = [r for r in rows if r["role"] == role]
        require(subset, f"Empty {role} partition")
        write_table(out / f"{role}.csv", subset)
        if role == "train":
            folds.create(root, out, subset)
        result[role] = dict(all=counts(subset))
        for kind in ("cross", "redock"):
            part = [r for r in subset if r["task"] == kind]
            require(part, f"Empty {role} {kind}")
            result[role][kind] = counts(part)
    write_json(out / "sizes.json", dict(roles=result, pair_exclusions=excluded))
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("atlas", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    print(json.dumps(selected(a.atlas, a.output), indent=2))

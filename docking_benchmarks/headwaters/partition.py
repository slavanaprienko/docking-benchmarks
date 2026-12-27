"""Assign intact protein families, then quarantine chemistry crossing a role boundary."""

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path

from .common import ADDED, components, endpoints, index, key, panels, records, require, write_rows
from .chemistry import Chemistry
from .screen import KEYS, barrier, conflicts, tokens

FAMILY_FIELDS = (*KEYS, "pfam")
NAMESPACE = "Headwaters-1"


def neighbors(root):
    direct = defaultdict(set)
    for kind in ("sequence", "pocket"):
        for r in records(root / f"{kind}-links.jsonl.gz"):
            a, b = r["left"], r["right"]
            require(a != b, f"Self link {a}")
            direct[a].add((kind, b))
            direct[b].add((kind, a))
    return direct


def group_keys(row, maps, direct):
    """Transitive family membership for one structure or a two-endpoint extension."""
    result = tokens(row, maps, FAMILY_FIELDS)
    for a in endpoints(row):
        for kind, b in direct[a]:
            result.add((kind, *sorted((a, b))))
    return result


def protein_conflicts(row, direct, blocked):
    reasons = {}
    for code in sorted(endpoints(row)):
        for kind, other in sorted(direct[code]):
            if other in blocked:
                reasons.setdefault(kind, other)
    return reasons


def native_data(root):
    raw = index(records(root / "structures.jsonl.gz"), "pdb")
    checks = index(records(root / "native-checks.jsonl.gz"), "pdb")
    added = index(records(root / "added.jsonl.gz"), "id")
    transferred = index(records(root / "added-checks.jsonl.gz"), "pdb")
    require(
        {p for p, r in raw.items() if r["status"] == "pass"} == checks.keys(),
        "Incomplete native physical checks",
    )
    require(
        {p for p, r in added.items() if r["status"] == "pass"} == transferred.keys(),
        "Incomplete extension physical checks",
    )
    return {**raw, **added}, {**checks, **transferred}


def units(root):
    """One development unit per PDB. Both sides of a legacy pair are reserved together."""
    hist = panels()
    old = [r for r in hist if r["panel"] not in ADDED]
    ext = [r for r in hist if r["panel"] in ADDED]
    maps = index(records(root / "proteins.jsonl.gz"), "pdb")
    direct = neighbors(root)
    coverage = json.loads((root / "pockets.json").read_text())["coverage"]
    molecules = index(records(root / "queries.jsonl.gz"), "id")
    core, chem = barrier(old, maps, molecules)
    extra, other = barrier(ext, maps, molecules)
    primary = set().union(*map(endpoints, old))
    supplementary = set().union(*map(endpoints, ext))
    audit = index(records(root / "screen.jsonl.gz"), "id")
    raw, checks = native_data(root)
    active, log = {}, {}
    candidates = {p for p, r in audit.items() if not r["exclusions"]}
    require(candidates == raw.keys(), "Screen and preparation disagree")
    require(
        not set(json.loads((root / "sequences.json").read_text())["unmapped"])
        & {p for p in candidates if "/" not in p},
        "A development sequence is missing",
    )
    historical = {r["panel"] + "/" + r["case"]: r for r in ext}
    for name, first in sorted(audit.items()):
        if first["exclusions"]:
            log[name] = dict(id=name, role="excluded", reason="screen")
            continue
        r = raw[name]
        reason = {}
        if r["status"] != "pass":
            reason["structure"] = r["status"]
        elif checks[name]["failed"]:
            reason["physical"] = checks[name]["failed"]
        elif name in historical:
            row = historical[name]
            graph = molecules[name]
        else:
            row = dict(receptor=name, reference=name)
            graph = r["chemistry"]
        if reason:
            log[name] = dict(id=name, role="excluded", reason=next(iter(reason)), matches=reason)
            continue
        if not coverage.get(row["receptor"]):
            reason["missing_site"] = row["receptor"]
        for code in sorted(endpoints(row)):
            if not maps[code]["accessions"]:
                reason["missing_accession"] = code
        reason.update(protein_conflicts(row, direct, primary))
        # Recheck the *emitted* CCD graph, even if the upstream SMILES passed.
        reason.update(conflicts(row, maps, graph, core, chem))
        if reason:
            log[name] = dict(id=name, role="excluded", reason="final_guard", matches=reason)
            continue
        related = conflicts(row, maps, graph, extra, other)
        related.update(protein_conflicts(row, direct, supplementary))
        active[name] = dict(
            id=name,
            receptor=row["receptor"],
            reference=row["reference"],
            chemistry=graph,
            added=name in historical,
            historical=related,
        )
    return active, log, maps, direct


def assign_groups(groups, active, previous, pairs):
    """Reserve entire families. Only previously unlisted entries can become test cases.

    A mixed family can supply new cross-docks if both endpoints are new. Quarantine
    its older relatives. Bound the sacrifice of potential training data to 16
    structures or four times the number of new entries in the family.
    """
    roles, strata = {}, defaultdict(list)
    eligible = {
        k for k, r in active.items() if k not in previous and not r["added"] and not r["historical"]
    }
    usable = {q for q, p in pairs if q in eligible and p in eligible}
    for g, members in sorted(groups.items()):
        new = eligible.intersection(members)
        if any(active[k]["added"] for k in members):
            roles[g] = "train"
        elif previous.isdisjoint(members) or (
            new & usable and len(members) - len(new) <= max(16, 4 * len(new))
        ):
            roles[g] = "test"
        else:
            strata[len(members).bit_length()].append(g)

    # Approximate one in four remaining groups within each power-of-two size bin.
    # A single very large family is never cut to manufacture a sample ratio.
    for bucket, members in strata.items():
        ordered = sorted(members, key=lambda g: key(NAMESPACE, "validation", bucket, g))
        n = (len(members) + 2) // 4
        for rank, g in enumerate(ordered):
            roles[g] = "validation" if rank < n else "train"
    return roles


def partition(root):
    active, log, maps, direct = units(root)
    previous = set(json.loads((root / "prior.json").read_text())["candidates"])
    components_by_id = components(active, lambda r: group_keys(r, maps, direct))
    groups = {key(NAMESPACE, "family", items)[:16]: items for items in components_by_id.values()}
    require(len(groups) == len(components_by_id), "Family digest collision")
    projections = ((r["query"], r["receptor"]) for r in records(root / "projections.jsonl.gz"))
    assignments = assign_groups(groups, active, previous, projections)
    reserved = Chemistry()
    memberships = {}
    for role in ("test", "validation", "train"):
        accepted = []
        for g, items in sorted(groups.items()):
            if assignments[g] != role:
                continue
            for name in items:
                row = active[name]
                if role == "test" and name in previous:
                    log[name] = dict(id=name, role="excluded", group=g, reason="prior")
                    continue
                if role != "train" and row["historical"]:
                    log[name] = dict(
                        id=name, role="excluded", group=g, reason="added_overlap", matches=row["historical"]
                    )
                    continue
                hits = reserved.conflicts(row["chemistry"])
                if hits:
                    log[name] = dict(id=name, role="excluded", group=g, reason="chemistry", matches=hits)
                    continue
                memberships[name] = (role, g)
                log[name] = dict(id=name, role=role, group=g)
                accepted.append(name)
        for name in accepted:
            reserved.add(name, active[name]["chemistry"])
    return memberships, [log[k] for k in sorted(log)]


def main(root, out):
    allocated, log = partition(root)
    write_rows(out / "decisions.jsonl.gz", log)
    print("Assigned structures and added pairs", Counter(v[0] for v in allocated.values()))
    print("Protein groups", Counter(role for role, group in set(allocated.values())))
    print("Exclusions", Counter(x["reason"] for x in log if x["role"] == "excluded"))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("atlas", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    main(args.atlas, args.output)

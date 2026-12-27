"""Build a historical panel index and reject overlap before downloading coordinates."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

from .common import (
    ADDED,
    ORIGINAL,
    COMPANION,
    digest,
    endpoints,
    index,
    panels,
    records,
    require,
    write_json,
    write_rows,
)
from .chemistry import Chemistry, features
from ..fingerprints import hashes

KEYS = ("accessions", "c30", "c50")


def tokens(row, maps, keys=KEYS):
    return {("pdb", code) for code in endpoints(row)} | {
        (field, value) for code in endpoints(row) for field in keys for value in maps[code][field]
    }


def benchmark_hashes():
    lookup = {p: hashes(p) for p in ORIGINAL + ADDED + COMPANION}
    for p in ("astex", "wierbowski-added"):
        lookup[p].update(hashes("repairs"))
    return lookup


def panel_index(staged, companion):
    from rdkit import Chem

    lookup = benchmark_hashes()
    for r in panels():
        panel, case = r["panel"], r["case"]
        root = companion if panel in COMPANION else staged
        name = f"inputs/{case}/query.sdf"
        path = root / panel / name
        expected = lookup[panel][name]
        require(digest(path) == expected, f"Changed query {panel} {case}")
        mols = list(Chem.SDMolSupplier(str(path), removeHs=False))
        require(len(mols) == 1, f"Expected one query {panel} {case}")
        yield dict(id=f"{panel}/{case}", query=expected, **features(mols[0]))


def barrier(rows, maps, ligands):
    known = {}
    chem = Chemistry()
    for r in rows:
        i = f"{r['panel']}/{r['case']}"
        for token in sorted(tokens(r, maps)):
            known.setdefault(token, i)
        chem.add(i, ligands[i])
    return known, chem


def conflicts(r, maps, ligand, known, chem):
    reasons = {}
    for code in sorted(endpoints(r)):
        if not maps[code]["c30"] or not maps[code]["c50"]:
            reasons["unmapped"] = code
    for token in sorted(tokens(r, maps)):
        if token in known:
            reasons.setdefault(token[0], known[token])
    reasons.update(chem.conflicts(ligand))
    return reasons


def screen(root):
    from rdkit import Chem

    maps = index(records(root / "proteins.jsonl.gz"), "pdb")
    historical = panels()
    features_by_case = index(records(root / "queries.jsonl.gz"), "id")
    protected = [r for r in historical if r["panel"] not in ADDED]
    known, chem = barrier(protected, maps, features_by_case)
    reserved = set().union(*map(endpoints, historical))
    logs, passed = [], []
    for r in historical:
        if r["panel"] not in ADDED:
            continue
        name = f"{r['panel']}/{r['case']}"
        molecule = features_by_case[name]
        why = conflicts(r, maps, molecule, known, chem)
        if r["selection"] != "keep":
            why[r["selection"]] = name
        logs.append(dict(id=name, exclusions=why))
    by_graph = {}
    for r in records(root / "inventory.jsonl.gz"):
        p = r["pdb"]
        model = {"receptor": p, "reference": p}
        why = {}
        if p in reserved:
            why["historical_entry"] = p
        try:
            if r["smiles"] not in by_graph:
                by_graph[r["smiles"]] = features(Chem.MolFromSmiles(r["smiles"]))
            by_graph_result = by_graph[r["smiles"]]
        except (ValueError, RuntimeError):
            why["graph"] = p
            by_graph_result = None
        if by_graph_result:
            why.update(conflicts(model, maps, by_graph_result, known, chem))
        logs.append(dict(id=p, exclusions=why, chemistry=by_graph_result))
        if not why:
            passed.append(r)
    counts = defaultdict(Counter)
    for row in logs:
        group = row["id"].split("/")[0] if "/" in row["id"] else "pdb"
        counts[group].update(total=1)
        counts[group].update(row["exclusions"].keys() or ["pass"])
    write_rows(root / "screen.jsonl.gz", logs)
    write_rows(root / "candidates.jsonl.gz", passed)
    write_json(root / "screen.json", counts)
    print(dict(counts))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--inputs", type=Path)
    parser.add_argument("--companions", type=Path)
    args = parser.parse_args()
    if args.inputs:
        require(args.companions, "Supply both the main and companion input directories")
        write_rows(args.root / "queries.jsonl.gz", list(panel_index(args.inputs, args.companions)))
    screen(args.root)

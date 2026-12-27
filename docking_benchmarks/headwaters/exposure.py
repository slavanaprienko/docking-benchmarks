"""Judge-side checks for structure inventories from previous work."""

from hashlib import sha256
import json
import re

from .common import ROLES, endpoints, panels, records, require, table


def codes(path):
    """An inventory contains one four-character PDB identifier per nonblank line."""
    ids = {line.strip().upper() for line in path.read_text(encoding="utf-8").splitlines() if line.strip()}
    require(ids and all(re.fullmatch("[0-9][A-Z0-9]{3}", s) for s in ids), f"Invalid PDB list {path.name}")
    return ids


def history(pool, directory):
    paths = sorted(directory.glob("*.txt"))
    require(paths, "Provide at least one .txt inventory")
    combined, ledger = set(), {}
    historical = set().union(*(endpoints(r) for r in panels()))
    for path in paths:
        require(re.fullmatch("[A-Za-z0-9_-]+", path.stem), "Use a short source name")
        ids = codes(path)
        combined.update(ids)
        signature = sha256("".join(s + "\n" for s in sorted(ids)).encode("ascii")).hexdigest()
        ledger[path.stem] = dict(
            entries=len(ids),
            sha256=signature,
            intersection=sorted(ids & pool),
            historical=sorted(ids & historical),
        )
    return dict(candidates=sorted(combined & pool), sources=ledger), combined


def audit(atlas, directory, verify=False):
    """Only disclose counts. Any known release entry invalidates the claim of a new holdout."""
    pool = {r["pdb"] for r in records(atlas / "candidates.jsonl.gz")}
    result, union = history(pool, directory)
    if verify:
        require(result == json.loads((atlas / "prior.json").read_bytes()), "Exposure ledger differs")
    historical = {r["panel"] + "/" + r["case"]: r for r in panels()}
    matches = {}
    for role in ROLES:
        current = set()
        for row in table(atlas / (role + ".csv")):
            unit = row["query_unit"]
            if unit in historical:
                current.update(endpoints(historical[unit]))
            else:
                current.update([row["query"], row["receptor"]])
        matches[role] = len(current & union)
    require(matches["test"] == 0, f"Previous inventory includes {matches['test']} release-test entries")
    return dict(inventories=len(result["sources"]), unique_entries=len(union), shared_entries=matches)

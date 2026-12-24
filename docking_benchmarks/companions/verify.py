"""Check both companion lists and their exclusions without downloading structures."""

import csv
from hashlib import sha256
import json
import math

from . import COORDS, FILES, SITES, roster
from .selection import blocked_entries, protein_groups
from ..cpu.audit import require, valid_sha


def verify_companions(data, existing):
    root = data / "companions"
    archive = json.loads((data / "added/posex/registration.json").read_text())
    with (data / "original/cohorts.csv").open() as stream:
        astex = {r["target"]: r["occupied"] == "1" for r in csv.DictReader(stream) if r["panel"] == "Astex"}
    redocking = {r["key"]: r for r in archive["roster"] if r["panel"] == "self"}
    blocked = blocked_entries(archive["roster"], data)
    ids = set(existing)
    for panel, sources, size, groups in (("astex-reverse", astex, 488, 53), ("redocking", redocking, 352, 313)):
        rows = roster(panel, root)
        with (root / panel / "selection.csv").open() as stream:
            ledger = list(csv.DictReader(stream))
        names = {r["target"] for r in rows}
        decisions = {r["source"]: r for r in ledger}
        require(decisions.keys() == sources.keys() and len(decisions) == len(ledger),
                f"{panel}: every candidate needs exactly one decision")
        require(len(rows) == len(names) == size and names.isdisjoint(ids),
                f"{panel}: count, uniqueness or overlap failure")
        ids.update(names)
        require(len({r["group"] for r in rows}) == groups, f"{panel}: unexpected group count")
        kept = {r["source"]: r["target"] for r in ledger if r["target"]}
        require(kept == {r["source"]: r["target"] for r in rows} and len(kept) == size,
                f"{panel}: decision ledger differs from the roster")
        for key, row in decisions.items():
            require(row["reason"] and (row["reason"] == "included") == bool(row["target"]),
                    f"{panel}: ambiguous decision for {key}")
            if panel == "redocking":
                reason = blocked.get(redocking[key]["receptor_entry"], "included")
                require(row["reason"] == reason, f"Mismatched source exclusion at {key}")
            else:
                require(astex[key] == (row["reason"] != "apo receptor"), f"Astex occupancy changed at {key}")
        if panel == "redocking":
            cluster = protein_groups(archive["entries"], [redocking[key] for key in kept])
        for row in rows:
            key = row["target"]
            require(row["status"] == "included" and row["site"] == SITES[panel], f"Wrong site type for {key}")
            require(all(valid_sha(row[name + "_sha256"]) for name in (*FILES, "truth.sdf")),
                    f"Invalid companion fingerprint at {key}")
            require(row["query.sdf_sha256"] != row["truth.sdf_sha256"], f"Query matches reference at {key}")
            values = [json.loads(row[col]) for col in COORDS]
            require(all(type(n) in (int, float) and math.isfinite(n) for n in values)
                    and min(values[3:]) > 0, f"Invalid box at {key}")
            expected = sha256(json.dumps([values[:3], values[3:]]).encode()).hexdigest()
            require(row["box.json_sha256"] == expected, f"Wrong box hash at {key}")
            if panel == "astex-reverse":
                group, donor = row["source"].split("_")
                require(key == f"rev_{donor}_{group}" and donor != group and row["group"] == group,
                        f"Invalid reversal at {key}")
                require(float(row["fit_angstrom"]) <= 2 and int(row["matched_ca"]) >= 6,
                        f"Invalid local alignment at {key}")
            else:
                require(key == row["source"] and row["group"] == cluster[key] and values[3:] == [24] * 3,
                        f"Invalid redocking group or case at {key}")

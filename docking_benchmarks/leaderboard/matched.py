"""Reconstruct and verify one matched CPU comparison from portable execution records."""

from collections import Counter, defaultdict
from copy import copy
from dataclasses import dataclass
from hashlib import sha256
import json

from ..case import all_boxes, command, LABELS, site_boxes
from ..companions import PANELS as COMPANIONS
from ..cpu.audit import (GNINA_SHA256, QVINA_SOURCE_SHA256, VINA_SHA256, inventory_digest,
                         portable_command, require, valid_sha)
from ..cpu.launch import METHODS
from ..evaluate import AUDIT_FIELDS, FIELDS, frozen_rows
from ..fingerprints import ENGINE_FILES, hashes
from ..quality.structures import verify as verify_metadata
from ..receipts import CONVERSION, TRACE
from ..run import SUITE, TIMEOUT
from ..sensitivity import sensitivity
from ..sites import PANEL as SITES
from .model import Cohort, load_cohort, number, read_rows
from .panel import read_scores


PANELS = (*SUITE, *COMPANIONS)
BASE = "results/matched"
PDBQT = ("vina", "qvina2")


@dataclass
class Records:
    audit: dict
    conversion: dict
    rows: list
    geometry: Counter


def check_inventory(audit, label, values):
    require(audit[label + "_count"] == len(values) and
            audit[label + "_inventory_sha256"] == inventory_digest(values),
            f"Changed {label} inventory for {audit['panel']}")


def check_launch(row, coords, lane_ids, index, converted):
    key, method = row["case"], row["engine"]
    label = f"{key}/{method}"
    status, timed = int(row["status"]), number(row["seconds"]) is not None
    expected_order = (METHODS.index(method) - index) % len(METHODS)
    require(int(row["engine_order"]) == expected_order and int(row["logical_cpu"]) in lane_ids,
            f"Wrong method order or CPU assignment for {label}")
    require(timed == (converted or method not in PDBQT), f"Inconsistent conversion at {label}")
    require(valid_sha(row["receipt_sha256"]), f"Missing execution receipt for {label}")
    require(valid_sha(row["prediction_sha256"]) if status == 0 else not row["prediction_sha256"],
            f"Inconsistent prediction digest for {label}")
    if timed:
        panel, bounds = coords
        intended = portable_command(command(key, panel, bounds, method))
        require(inventory_digest(intended) == row["command_sha256"], f"Different command or box at {label}")
    else:
        require(status == 125 and not row["command_sha256"], f"Unexpected command for {label}")
    if status:
        expected = "engine_failure" if timed else "preparation_failure"
        require(row["evaluation_error"] == expected and not row["rmsd_angstrom"],
                f"Incorrect failure classification for {label}")
    else:
        require(row["evaluation_error"] in ("", "evaluation_failure"), f"Unknown score status for {label}")
        require(not row["rmsd_angstrom"] or not row["evaluation_error"], f"Scoring error with RMSD at {label}")
    if not timed:
        details = ("conversion",)
    elif status == 124:
        details = ("timeout",)
    elif status == 126:
        details = ("no_output",)
    elif status:
        details = ("pdbqt_ring_type", "other_atom_type", "nonzero_exit")
    else:
        details = ("",) if row["rmsd_angstrom"] else ("unscored",)
    require(row["failure_detail"] in details, f"Wrong failure detail for {label}")


def check_worker(panel, audit, keys, data):
    prep = "posex" if panel.startswith("posex") else "standard"
    require(audit["panel"] == panel and audit["preparation"] == prep and audit["version"] == 1,
            f"Wrong study for {panel}")
    require(audit["architecture"] == "x86_64" and "AMD EPYC 9575F" in audit["cpu_model"]
            and audit["bootstrap_verified"]
            and audit["roster_verified"] and audit["settings"] == {"seed": 17, "threads": 1, "timeout": TIMEOUT}
            and audit["case_count"] == len(keys) and audit["cases"] == sorted(keys)
            and audit["methods"] == list(METHODS), f"Incorrect worker settings for {panel}")
    require(len(set(audit["logical_cpus"])) == audit["lanes"] == 32 and audit["physical_cores"] == 16,
            f"Different processor allocation for {panel}")
    for key in ("bootstrap_sha256", "worker_configuration_sha256", "worker_manifest_sha256"):
        require(valid_sha(audit[key]), f"Invalid worker identifier {key}")
    binaries = audit["binary_sha256"]
    require(binaries.keys() == set(METHODS) and all(map(valid_sha, binaries.values())) and
            binaries["gnina"] == binaries["ensemble"] and binaries["vina"] == VINA_SHA256,
            f"Incorrect programs for {panel}")
    roster = "target,status\n" + "".join(f"{key},included\n" for key in keys)
    require(sha256(roster.encode()).hexdigest() == audit["roster_sha256"], f"Roster changed for {panel}")
    inventory = hashes(panel, data=data)
    if panel in ("astex", "wierbowski-added"):
        inventory.update(hashes("repairs", data=data))
    inputs = {k: {f: inventory[f"inputs/{k}/{f}"] for f in ENGINE_FILES} for k in keys}
    require(inventory_digest(inputs) == audit["input_inventory_sha256"], f"Different inputs for {panel}")


def check_software(root, audit):
    """Tie all eleven panels to the same launcher binaries and downloaded releases."""
    software = json.loads((root / BASE / "software.json").read_text())
    require(software["bootstrap_sha256"] == audit["bootstrap_sha256"], "Unrelated installation receipt")
    versions = {"gnina": "1.3.3", "obabel": "3.1.1", "qvina2": "2.1", "smina": "2020.12.10", "vina": "1.2.7"}
    packages = {"gemmi": "0.7.5", "meeko": "0.6.1", "numpy": "1.26.4", "pillow": "13.0.0",
                "rdkit": "2023.9.5", "scipy": "1.13.1"}
    require(software["versions"] == versions and software["preparation"] == packages
            and software["python"] == "3.12.16", "Changed program or preparation versions")
    binaries = software["sha256"]
    require(len(binaries) == 9 and all(map(valid_sha, binaries.values())), "Missing installation hashes")
    for name, release in (("gnina-1.3.3", GNINA_SHA256), ("vina-1.2.7", VINA_SHA256),
                          ("qvina-source.tar.gz", QVINA_SOURCE_SHA256)):
        require(binaries.get("assets/" + name) == release, f"Unrecognized release for {name}")
    for method in METHODS:
        name = "gnina" if method == "ensemble" else method
        require(binaries.get("tools/" + name) == audit["binary_sha256"][method],
                f"Installed program differs from the one launched for {method}")
    require("tools/obabel" in binaries and "bin/smina" in binaries, "Missing conversion or smina executable")


def read_conversions(root, panel, keys, audit):
    accepted = {"meeko", "meeko_atom_altloc"} if panel.startswith("posex") else {"openbabel"}
    conversions = {}
    for row in read_rows(root, f"{BASE}/conversion/{panel}.csv"):
        key = row["case"]
        require(tuple(row) == CONVERSION and key not in conversions and key in keys,
                f"Invalid or duplicate conversion for {key}")
        require(number(row["seconds"]) is not None and valid_sha(row["receipt_sha256"]),
                f"Invalid conversion timing or receipt for {key}")
        if row["status"] == "0":
            require(row["receptor_preparation"] in accepted
                    and valid_sha(row["query_sha256"]) and valid_sha(row["protein_sha256"])
                    and valid_sha(row["protein_content_sha256"]),
                    f"Incorrect conversion for {key}")
        else:
            require(row["status"] == "125" and row["receptor_preparation"] in accepted | {""},
                    f"Incorrect conversion failure for {key}")
        conversions[key] = row
    require(conversions.keys() == keys, f"Incomplete conversion table for {panel}")
    check_inventory(audit, "pdbqt_receipt", {k: row["receipt_sha256"] for k, row in conversions.items()})
    return conversions


def load_panel(board, panel, coords, index):
    root = board.root
    keys = {r["target"]: i for i, r in enumerate(frozen_rows(panel, root / "datasets"))}
    audit = json.loads((root / BASE / "audit" / f"{panel}.json").read_text())
    check_worker(panel, audit, keys, root / "datasets")
    conversions = read_conversions(root, panel, keys.keys(), audit)
    rows = list(read_rows(root, f"{BASE}/{panel}.csv"))
    require(rows and tuple(rows[0]) == FIELDS + AUDIT_FIELDS + TRACE, f"Wrong columns for {panel}")
    scores = read_scores(board, panel, root / BASE / f"{panel}.csv", METHODS, rows=rows)
    lanes, receipts, predictions = {}, {}, {}
    checks, geometry = Counter(), Counter()
    for row in rows:
        key, method = row["case"], row["engine"]
        label = f"{key}/{method}"
        require(row["batch"] == "corrected" and row["cpu"] == audit["cpu_model"]
                and coords[key][0] == panel, f"Wrong study identity at {label}")
        converted = conversions[key]["status"] == "0"
        check_launch(row, coords[key], audit["logical_cpus"], keys[key], converted)
        require(lanes.setdefault(key, row["logical_cpu"]) == row["logical_cpu"], f"CPU lane changed at {label}")
        receipts[label] = row["receipt_sha256"]
        if row["seconds"]:
            checks["command_and_box_verified"] += 1
        if row["prediction_sha256"]:
            checks["prediction_verified"] += 1
            predictions[label] = row["prediction_sha256"]
            if method in PDBQT:
                checks["pdbqt_map_verified"] += 1
        geometry.update(sensitivity(row))
    checks["input_verified"] = 3 * len(keys)
    checks["pdbqt_verified"] = 2 * sum(row["status"] == "0" for row in conversions.values())
    require(checks == Counter(audit["artifact_checks"]), f"Artifact counts differ for {panel}")
    check_inventory(audit, "receipt", receipts)
    check_inventory(audit, "prediction", predictions)
    check_inventory(audit, "score", {})  # Engine workers do not receive reference structures.
    for method, results in scores.items():
        grouped = defaultdict(dict)
        for key, value in results.items():
            grouped[index[key]][key] = value
        for cid, records in grouped.items():
            require(records.keys() == board.cohorts[cid].cases.keys(), f"Incomplete scores for {cid}")
            board.outcomes[cid, "CPU", LABELS[method]] = records
    return Records(audit, conversions, rows, geometry)


def alternative_sites(board):
    """Use a separate set of outcomes so the sensitivity run cannot enter the main tables."""
    panel = SITES
    primary = board.cohorts["astex"]
    coords = site_boxes(board.root)
    require(coords.keys() <= primary.cases.keys() and all(primary.cases[k].site == "occupied" for k in coords),
            "A changed site must have an occupied alternate receptor")
    alt = copy(board)
    alt.cohorts = {panel: Cohort(dict(primary.spec, id=panel, title="Astex alternative sites"),
                                 {k: primary.cases[k] for k in coords}, True)}
    alt.outcomes = {}
    alt.study = {panel: load_panel(alt, panel, coords, dict.fromkeys(coords, panel))}
    for key in coords:
        first = board.study["astex"].conversion[key]
        second = alt.study[panel].conversion[key]
        # Open Babel writes the input directory into the receptor name remark.
        # Compare every other byte, retaining the original hashes in both receipts.
        for field in ("status", "receptor_preparation", "protein_content_sha256", "query_sha256"):
            require(first[field] == second[field], f"Site change affected {field} for {key}")
    return alt


def published(frozen):
    """Replace all CPU outcomes with the new study, keeping the archive immutable."""
    board = copy(frozen)
    board.cohorts = dict(frozen.cohorts)
    board.outcomes = dict(frozen.outcomes)
    entries, groups = verify_metadata(board.root / "datasets")
    board.entries = {row["case"]: row for row in entries}
    board.keep = {row["case"] for row in entries if row["selection"] == "keep"}
    board.redocking_groups = {r["case"]: r["joint_group"] for r in groups}
    # Annotate the published comparison without modifying any archived cohort.
    pb = board.cohorts["posebusters"].spec
    grouping = dict(path="datasets/metadata/redocking-groups.csv", case_column="case",
                    group_column="panel_group", filter={"panel": "posebusters"})
    pb = dict(pb, expected_groups=293, group_label="shared accession or sequence",
              roster=dict(pb["roster"], group_lookup=grouping))
    board.cohorts["posebusters"] = load_cohort(board.root, pb)
    companions = json.loads((board.root / BASE / "companions.json").read_text())
    require(list(companions) == list(COMPANIONS), "Companion studies changed")
    for name, spec in companions.items():
        require(name == spec["id"] and name not in board.cohorts, "Invalid companion cohort")
        board.cohorts[name] = load_cohort(board.root, spec)
    index = {key: cid for cid, cohort in board.cohorts.items() for key in cohort.cases}
    coords = all_boxes(board.root)
    require(coords.keys() == index.keys() and sum(len(c.cases) for c in board.cohorts.values()) == len(coords),
            "Duplicate or unknown cases in published rosters")
    require(coords.keys() == board.entries.keys()
            and all(coords[k][0] == r["panel"] for k, r in board.entries.items()),
            "PDB index and registered cases differ")
    board.study = {panel: load_panel(board, panel, coords, index) for panel in PANELS}
    board.sites = alternative_sites(board)
    first = board.study[PANELS[0]].audit
    check_software(board.root, first)
    for field in ("cpu_model", "logical_cpus", "bootstrap_sha256", "binary_sha256"):
        require(all(record.audit[field] == first[field] for record in (*board.study.values(), *board.sites.study.values())),
                f"Differing {field} across panels")
    require(sum(len(record.rows) for record in board.study.values()) == len(coords) * len(METHODS),
            "Incomplete published study")
    return board

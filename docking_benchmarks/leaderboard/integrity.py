"""Offline checks for frozen inputs, audit inventories and outcome coverage."""

import hashlib
import json
from collections import defaultdict

from docking_benchmarks.case import verify_boxes
from docking_benchmarks.companions.verify import verify_companions
from docking_benchmarks.cpu.launch import METHODS
from docking_benchmarks.fingerprints import reference_hashes
from docking_benchmarks.tide.roster import verify_original

from .model import read_rows


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_digests(root):
    """Check the committed evidence without fetching structures or using a Git checkout."""
    index = root / "SHA256SUMS"
    expected = {file.relative_to(root).as_posix()
                for part in ("datasets", "environments", "results")
                for file in (root / part).rglob("*")
                if file.is_file() and (file.suffix in {".csv", ".json", ".sha256", ".tsv", ".txt"}
                                       or file.name.endswith(".jsonl.gz"))}
    for line in index.read_text().splitlines():
        fingerprint, path = line.split("  ", 1)
        if path not in expected or sha(root / path) != fingerprint:
            raise ValueError(f"Unknown, duplicate or modified benchmark evidence: {path}")
        expected.remove(path)
    if expected:
        raise ValueError(f"Evidence without a registered digest: {sorted(expected)}")


def verify_audit(root, dataset):
    """Tie each audited worker to the published inputs, methods, hardware and status counts."""
    if dataset == "repairs":
        panel, scores = "corrections", "repaired-inputs"
    else:
        panel, scores = "added/" + dataset, dataset + "-added"
    base = root / "datasets" / panel
    expected = {r["target"] for r in read_rows(base, "roster.csv")}
    records = defaultdict(dict)
    for row in read_rows(root, f"results/records/{scores}.csv"):
        key, method = row["case"], row["engine"]
        if method in records[key] or key not in expected:
            raise ValueError(f"Unexpected or repeated result in {dataset}: {key}/{method}")
        records[key][method] = row
    input_hash = sha(base / "input-manifest.json")
    roster_hash = sha(base / "roster.csv")
    for path in sorted((root / "results/audits" / dataset).glob("worker-*.json")):
        audit = json.loads(path.read_text())
        keys = set(audit["cases"])
        if not keys <= expected or len(keys) != len(audit["cases"]) or len(keys) != audit["case_count"]:
            raise ValueError(f"Duplicate or changed cases in {path}")
        expected.difference_update(keys)
        if (not audit["roster_verified"] or not audit["bootstrap_verified"]
                or audit["frozen_inputs_sha256"] != input_hash or audit["frozen_roster_sha256"] != roster_hash
                or sorted(audit["methods"]) != sorted(METHODS)
                or audit["preparation"] != ("posex" if dataset == "posex" else "standard")):
            raise ValueError(f"Incorrect input, method or environment provenance in {path}")
        for key in keys:
            if set(records[key]) != set(METHODS):
                raise ValueError(f"Methods incomplete for {key} in {dataset}")
        rows = [r for key in keys for r in records[key].values()]
        launched = sum(r["seconds"] != "" for r in rows)
        outputs = sum(r["status"] == "0" for r in rows)
        checks = audit["artifact_checks"]
        if (len(rows) != audit["receipt_count"] or any(r["cpu"] != audit["cpu_model"] for r in rows)
                or launched != checks["command_and_box_verified"]
                or outputs != checks["prediction_verified"] or outputs != audit["prediction_count"]):
            raise ValueError(f"Attempt, hardware or output count differs from audit in {path}")
    if expected:
        raise ValueError(f"Missing audited cases in {dataset}: {sorted(expected)}")


def verify(board):
    verify_digests(board.root)
    original = board.root / "datasets/original"
    verify_original(original / "tide")
    source = json.loads((original / "sources.json").read_text())
    rosters = {**source["original_roster_sha256"], "frozen-inputs.csv": source["frozen_inputs_sha256"],
               "frozen-references.csv": source["frozen_references_sha256"]}
    for path, expected in rosters.items():
        if sha(original / path) != expected:
            raise ValueError(f"Frozen roster or reference changed: {path}")
    for dataset in ("posex", "tide", "wierbowski", "repairs"):
        verify_audit(board.root, dataset)
    seen = set()
    non_posex = set()
    for cohort in board.cohorts.values():
        if seen.intersection(cohort.cases):
            raise ValueError(f"Shared case identifier across rosters at {cohort.id}")
        seen.update(cohort.cases)
        if not cohort.id.startswith("posex"):
            non_posex.update(cohort.cases)
        for backend in (("CPU", "GPU") if cohort.id == "posex" else ("CPU",)):
            summaries = board.summaries(cohort.id, backend)
            if len(summaries) != (5 if backend == "CPU" else 6) or any(r.missing for r in summaries):
                raise ValueError(f"Incomplete {backend} evidence for {cohort.id}")
    verify_boxes(board.root, seen)
    verify_companions(board.root / "datasets", seen)
    if set(reference_hashes(board.root / "datasets")) != non_posex:
        raise ValueError("Experimental references do not cover the frozen non-PoseX cases")
    astex = json.loads((board.root / "datasets/original/astex-reference-poses.json").read_text())
    if astex.keys() != board.cohorts["astex"].cases.keys():
        raise ValueError("Astex reference poses do not cover the frozen cases")

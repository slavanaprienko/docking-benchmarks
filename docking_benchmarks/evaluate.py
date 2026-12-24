"""Score a complete, frozen panel with one first-pose rule for every method."""

import argparse
from contextlib import contextmanager
from concurrent.futures import ProcessPoolExecutor
import csv
import json
import math
import multiprocessing as mp
from pathlib import Path
import sys
from tempfile import NamedTemporaryFile
from zipfile import ZipFile

from docking_benchmarks.fingerprints import check_inputs, check_references
from docking_benchmarks.poses import make_evaluator, score_pose
from docking_benchmarks.protocol import FLAGS
from docking_benchmarks.companions import PANELS as COMPANIONS, SITES, roster as companion_roster
from docking_benchmarks.repair import ASTEX, WIERBOWSKI
from docking_benchmarks.run import METHODS, digest, predicted_path, read_roster

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "datasets"
ADDITIONS = DATA / "added"
POSEX_SHA256 = "66e2314ddcd9eea769a8fb000ffe21be5d6bbf799eb3ebe288ad657490eae186"
PANELS = {
    **COMPANIONS,
    "repairs": "Repaired inputs", "astex-sites": "Astex-largest-marker",
    "astex": "Astex", "posebusters": "PoseBusters-v2", "tide": "Tide-2026",
    "wierbowski": "Wierbowski", "posex": "PoseX-CD",
    "posex-added": "PoseX-extension", "wierbowski-added": "Wierbowski-extension",
    "tide-added": "Tide-extension",
}
AUDIT_FIELDS = ("aromatic_rmsd_angstrom", "aromatic_valid_top1", "aromatic_error")
FIELDS = ("panel", "batch", "site", "case", "cpu", "engine", "status", "seconds",
          "rmsd_angstrom", "within_2A", "valid_top1", "evaluation_error", *FLAGS)


def frozen_rows(panel, data=DATA):
    if panel == "astex-sites":
        from .sites import roster
        return [dict(r, status="included", occupied="1") for r in roster(data)]
    if panel in COMPANIONS:
        return companion_roster(panel, data / "companions")
    if panel == "repairs":
        rows = [r for r in frozen_rows("astex", data) if r["target"] in ASTEX]
        return rows + [{"target": WIERBOWSKI, "status": "included", "panel": "Wierbowski-extension"}]
    if panel.endswith("-added"):
        return read_roster(data / "added" / panel.removesuffix("-added") / "roster.csv")
    with (data / "original/cohorts.csv").open() as stream:
        return [row for row in csv.DictReader(stream) if row["panel"] == PANELS[panel]]


def validate_roster(root, panel, case=None, *, require_marker=False):
    """Use registered identifiers and strata, never the set of successful outputs."""
    frozen = {r["target"]: r for r in frozen_rows(panel)}
    descriptor = root / "panel.json"
    settings = json.loads(descriptor.read_text()) if descriptor.is_file() else {}
    if settings.get("panel", panel) != panel:
        raise ValueError("The staged inputs belong to a different panel")
    repaired = settings.get("repaired", False)
    if repaired and panel == "wierbowski-added":
        frozen[WIERBOWSKI]["status"] = "included"
    actual = {r["target"]: r for r in read_roster(root / "roster.csv")}
    if case:
        if case not in frozen or case not in actual:
            raise ValueError(f"Unknown or unprepared case {case}")
        frozen = {case: frozen[case]}
    elif frozen.keys() != actual.keys():
        raise ValueError(f"Prepared {panel} roster differs from {len(frozen)} registered cases")
    for key, row in frozen.items():
        if actual[key]["status"] != row["status"]:
            raise ValueError(f"Prepared case status differs for {key}")
    check_inputs(root, panel, frozen.values(), require_marker=require_marker, repaired=repaired)
    return list(frozen.values())


@contextmanager
def references(answers, panel, rows):
    if panel not in {"posex", "posex-added"}:
        check_references(answers, rows, panel=panel)
        yield None
        return

    import pymol2

    if digest(answers) != POSEX_SHA256:
        raise ValueError("Expected the pinned posex_set.zip as --answers")
    base = ADDITIONS / "posex"
    if panel == "posex":
        entries = json.loads((base / "registration.json").read_text())["roster"]
        entries = [row for row in entries if row["panel"] == "cross"]
    else:
        entries = json.loads((base / "candidates.json").read_text())
    candidates = {row["key"]: row for row in entries}
    if not all(row["target"] in candidates for row in rows):
        raise ValueError("A registered case has no PoseX reference metadata")
    with pymol2.PyMOL() as app, ZipFile(answers) as archive:
        if app.cmd.get_version()[0] != "3.0.0":
            raise ValueError("The PoseX alignment requires PyMOL 3.0.0")
        yield app.cmd, archive, candidates


def attempt(args, key, method):
    """Locate one prediction and verify its identity before molecular evaluation."""
    if args.predictions:
        path = args.predictions / f"{key}.sdf"
        return ({"status": 0 if path.is_file() else 1}, path, None)
    matches = [p for p in args.runs if (p / "runs" / key / method / "result.json").is_file()]
    if len(matches) != 1:
        raise ValueError(f"Expected one run record for {key}/{method}, got {len(matches)}")
    directory = matches[0] / "runs" / key / method
    record = json.loads((directory / "result.json").read_text())
    if (record["target"], record["engine"]) != (key, method):
        raise ValueError(f"Mismatched run record for {key}/{method}")
    if "input_sha256" in record:
        inputs = record["input_sha256"]
        for name in ("protein.pdb", "query.sdf", "box.json"):
            src = args.root / "inputs" / key / name
            if (src.is_file() and inputs.get(name) != digest(src)) or (not src.is_file() and name in inputs):
                raise ValueError(f"Run used a different {name} for {key}/{method}")
    path = predicted_path(directory, method)
    if record["status"] == 0:
        if not path.is_file() or digest(path) != record["prediction_sha256"]:
            raise ValueError(f"Prediction missing or changed for {key}/{method}")
    if record.get("seconds") is not None:
        elapsed = float(record["seconds"])
        if not math.isfinite(elapsed) or elapsed < 0:
            raise ValueError(f"Invalid invocation time for {key}/{method}")
    return record, path, matches[0] / "pdbqt" / key / "query.pdbqt"


def evaluate_one(args, row, method, evaluator, posex):
    key = row["target"]
    attempt_data, prediction, pdbqt = attempt(args, key, method)
    status = int(attempt_data["status"])
    score = {}
    error = ""
    if row["status"] != "included" or attempt_data.get("stage") == "preparation":
        error = "preparation_failure"
        status = status or 1
    elif status:
        error = "engine_failure"
    else:
        try:
            score = score_pose(evaluator, args.root / "inputs" / key, prediction,
                               args.answers / key / "truth.sdf", pdbqt=pdbqt, posex=posex,
                               corrected=args.corrected, audit_aromaticity=getattr(args, "audit_aromaticity", False))
        except Exception as exc:
            # One malformed output must never move a later pose into first place.
            print(f"{key}/{method}: {exc!r}", file=sys.stderr)
            error = "evaluation_failure"
    panel = row["panel"] if args.panel == "repairs" else PANELS[args.panel]
    if args.panel == "posex-added":
        panel += "-" + row["cohort"]
    site = SITES.get(args.panel, "independent")
    if panel in ("Astex", "Astex-largest-marker"):
        site = "occupied" if row["occupied"] == "1" else "apo"
    elif args.panel == "posebusters":
        site = "crystal-centered"
    batch = row.get("batch", "extension")
    if args.corrected or args.panel == "repairs":
        batch = "corrected"
    result = dict(panel=panel, batch="smoke" if args.case else batch,
                  site=site, case=key, cpu=attempt_data.get("cpu_model", ""), engine=method,
                  status=status, seconds=attempt_data.get("seconds"), rmsd_angstrom=score.get("rmsd"),
                  within_2A=int(score.get("geometry", False)), valid_top1=int(score.get("joint", False)),
                  evaluation_error=error)
    result.update({name: int(value) for name, value in score.get("flags", {}).items()})
    if getattr(args, "audit_aromaticity", False):
        result.update({name: score.get(name) for name in AUDIT_FIELDS})
    return result


def save(records, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(mode="w", dir=path.parent, delete=False, newline="") as stream:
        fields = FIELDS + AUDIT_FIELDS if records and AUDIT_FIELDS[0] in records[0] else FIELDS
        writer = csv.DictWriter(stream, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(sorted(records, key=lambda r: (r["panel"], r["case"], r["engine"])))
    Path(stream.name).replace(path)


def score_cases(args, rows, methods):
    evaluator = make_evaluator()
    records = []
    with references(args.answers, args.panel, rows) as posex:
        for i, row in enumerate(rows, 1):
            for method in methods:
                records.append(evaluate_one(args, row, method, evaluator, posex))
            if i % 25 == 0:
                print(f"Scored {i}/{len(rows)} cases", file=sys.stderr, flush=True)
    return records


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="Prepared directory with inputs/ and roster.csv")
    parser.add_argument("--panel", choices=PANELS, required=True)
    parser.add_argument("--answers", type=Path, required=True, help="CASE/truth.sdf tree, or posex_set.zip for PoseX")
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--runs", type=Path, nargs="+", help="One or more disjoint worker output directories")
    source.add_argument("--predictions", type=Path, help="Score an independent directory of CASE.sdf files")
    parser.add_argument("--name", help="Method name for --predictions")
    parser.add_argument("--methods", nargs="+", choices=METHODS, help="CPU runs to evaluate, default all five")
    parser.add_argument("--audit-aromaticity", action="store_true",
                        help="Also recompute RMSD after aromatic ring perception. The primary result stays unchanged.")
    parser.add_argument("--corrected", action="store_true",
                        help="Apply the documented corrections to the frozen evaluation")
    parser.add_argument("--case", help="Smoke test a single registered case")
    parser.add_argument("--workers", type=int, default=1, help="Independent scoring processes")
    parser.add_argument("--output", type=Path, required=True, help="New CSV file")
    args = parser.parse_args(argv)
    if args.predictions:
        if not args.predictions.is_dir() or not args.name or not args.name.strip() or args.methods:
            parser.error("--predictions requires a directory and --name, and cannot use --methods")
        methods = [args.name.strip()]
    else:
        methods = args.methods or METHODS
        if args.name or len(set(methods)) != len(methods):
            parser.error("Use distinct --methods for --runs, and reserve --name for --predictions")
    if args.output.exists():
        parser.error("Choose a new output file to preserve previous measurements")
    rows = validate_roster(args.root, args.panel, args.case)
    if args.workers < 1 or args.workers > len(rows):
        parser.error("Choose at least one evaluator and at most one per case")
    if args.workers == 1:
        records = score_cases(args, rows, methods)
    else:
        # Each child owns a separate PoseBusters instance and, for PoseX, PyMOL session.
        with ProcessPoolExecutor(args.workers, mp_context=mp.get_context("spawn")) as pool:
            shards = [pool.submit(score_cases, args, rows[i::args.workers], methods)
                      for i in range(args.workers)]
            records = [record for shard in shards for record in shard.result()]
    save(records, args.output)
    for method in methods:
        group = [r for r in records if r["engine"] == method]
        hits = sum(r["valid_top1"] for r in group)
        errors = sum(bool(r["evaluation_error"]) for r in group)
        print(f"{method}  {hits}/{len(group)} valid first poses  {errors} failures")


if __name__ == "__main__":
    main()

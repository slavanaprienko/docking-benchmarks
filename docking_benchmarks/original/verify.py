"""Verify a rebuilt input tree and optionally its isolated reference poses."""

import argparse
from collections import Counter
import csv
import json
from pathlib import Path

from .common import COUNTS, FILES, frozen_rows, require_hash


def verify(panel, inputs, answers=None):
    frozen = {row["target"]: row for row in frozen_rows(panel)}
    with (inputs / "roster.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if set(row["target"] for row in rows) != set(frozen) or len(rows) != len(frozen):
        raise ValueError("Prepared roster differs from the complete frozen cohort")
    input_manifest = json.loads((inputs / "input-manifest.json").read_text())
    expected_inputs = {"roster.csv"}
    expected_answers = set()
    input_mismatches, answer_mismatches = Counter(), 0
    if answers is not None:
        answer_manifest = json.loads((answers / "answer-manifest.json").read_text())
    failures = 0
    for row in rows:
        key = row["target"]
        reference = frozen[key]
        if (row["group"], row["site"], row["query"], row["receptor"]) != tuple(
                reference[name] for name in ("group", "site", "query", "receptor")):
            raise ValueError(f"Prepared case metadata differs for {key}")
        if row["status"] == "preparation_failed":
            failures += 1
            continue
        if row["status"] != "included":
            raise ValueError(f"Unexpected preparation status for {key}")
        for name in FILES:
            expected = reference[name + "_sha256"]
            if not expected:
                continue
            relative = f"inputs/{key}/{name}"
            expected_inputs.add(relative)
            actual = require_hash(inputs / relative, input_manifest[relative])
            if actual != expected:
                input_mismatches[name] += 1
        if answers is not None:
            relative = f"{key}/truth.sdf"
            expected_answers.add(relative)
            actual = require_hash(answers / relative, answer_manifest[relative])
            answer_mismatches += actual != reference["truth_sha256"]
    require_hash(inputs / "roster.csv", input_manifest["roster.csv"])
    if set(input_manifest) != expected_inputs or (answers is not None and set(answer_manifest) != expected_answers):
        raise ValueError("Prepared file manifest differs from the frozen file layout")
    return dict(panel=panel, cases=len(rows), preparation_failures=failures, input_hash_mismatches=dict(input_mismatches),
                answer_hash_mismatches=answer_mismatches if answers is not None else None)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", choices=COUNTS)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--answers", type=Path, help="Explicit isolated evaluator directory")
    parser.add_argument("--require-exact", action="store_true")
    args = parser.parse_args()
    result = verify(args.panel, args.inputs, args.answers)
    print(json.dumps(result, indent=2))
    return int(bool(result["preparation_failures"] or (args.require_exact and
               (result["input_hash_mismatches"] or result["answer_hash_mismatches"]))))


if __name__ == "__main__":
    raise SystemExit(main())

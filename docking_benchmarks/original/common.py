"""Shared frozen metadata, independent ligand embedding and isolated outputs."""

from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import re
from tempfile import TemporaryDirectory

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem

HERE = Path(__file__).resolve().parents[2] / "datasets/original"
COUNTS = {"astex": 1112, "wierbowski": 178, "posebusters": 308}
FILES = ("protein.pdb", "query.sdf", "box.json", "site.sdf")


def digest(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def require_hash(path, expected):
    actual = digest(path)
    if actual != expected:
        raise ValueError(f"SHA-256 mismatch for {Path(path).name}: expected {expected}, found {actual}")
    return actual


def sources():
    return json.loads((HERE / "sources.json").read_text())


def source_hash(path, name):
    return require_hash(path, sources()["source_files"][name]["sha256"])


def frozen_rows(panel):
    registry = sources()
    input_file, references_file = HERE / "frozen-inputs.csv", HERE / "frozen-references.csv"
    require_hash(input_file, registry["frozen_inputs_sha256"])
    require_hash(references_file, registry["frozen_references_sha256"])
    with input_file.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    with references_file.open(newline="") as stream:
        answers = {(row["panel"], row["target"]): row["truth_sha256"] for row in csv.DictReader(stream)}
    if (Counter(row["panel"] for row in rows) != COUNTS or len({(r["panel"], r["target"]) for r in rows}) != sum(COUNTS.values())
            or set(answers) != {(r["panel"], r["target"]) for r in rows}):
        raise ValueError("Frozen cohort counts or identifiers differ")
    for row in rows:
        key = row["target"]
        if not re.fullmatch(r"[A-Za-z0-9_-]+", key) or row["site"] not in ("0", "1"):
            raise ValueError(f"Invalid frozen identifier or site flag: {key}")
        for name in FILES:
            sha = row[name + "_sha256"]
            if (name == "site.sdf" and row["site"] == "0") != (not sha):
                raise ValueError(f"Frozen input manifest does not agree with site flag: {key}")
            if sha and not re.fullmatch(r"[0-9a-f]{64}", sha):
                raise ValueError(f"Invalid frozen input digest: {key}")
    if panel not in COUNTS:
        raise ValueError(f"Unknown benchmark cohort {panel}")
    return [dict(row, truth_sha256=answers[panel, row["target"]]) for row in rows if row["panel"] == panel]


def embed_query(smiles, *, max_iterations=250):
    """Use the original deterministic ETKDGv3 recipe without an observed pose."""
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        raise ValueError("Invalid canonical query SMILES")
    molecule = Chem.AddHs(molecule)
    options = AllChem.ETKDGv3()
    options.randomSeed, options.numThreads, options.maxIterations = 17, 1, max_iterations
    if AllChem.EmbedMolecule(molecule, options):
        options.useRandomCoords = True
        if AllChem.EmbedMolecule(molecule, options):
            raise ValueError("ETKDGv3 embedding failed")
    molecule = Chem.RemoveHs(molecule)
    block = Chem.MolToMolBlock(molecule)
    restored = Chem.MolFromMolBlock(block)
    if restored is None or Chem.MolToSmiles(restored, isomericSmiles=True) != smiles:
        raise ValueError("Embedded query graph changed during SDF serialization")
    return block.encode()


def heavy_points(molecule):
    points = molecule.GetConformer().GetPositions()[[atom.GetAtomicNum() > 1 for atom in molecule.GetAtoms()]]
    if not len(points) or not np.isfinite(points).all():
        raise ValueError("Missing or invalid heavy-atom coordinates")
    return points


def marker_box(points):
    low, high = points.min(0), points.max(0)
    return json.dumps([((low + high) / 2).tolist(), np.maximum(20, high - low + 8).tolist()]).encode()


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False, sort_keys=True) + "\n", encoding="utf-8")


def output_options(parser):
    parser.add_argument("--inputs", type=Path, required=True, help="New inference-only directory")
    parser.add_argument("--answers", type=Path, required=True, help="New separate directory for reference poses")
    parser.add_argument("--require-exact", action="store_true", help="Return nonzero if any output hash differs from the historical bytes")


class PreparedPanel:
    """Build a complete roster, recording preparation errors and byte-level parity."""

    def __init__(self, panel, input_root, answer_root, source_digests):
        self.panel, self.inputs, self.answers = panel, input_root, answer_root
        self.source_digests = source_digests
        self.frozen = {row["target"]: row for row in frozen_rows(panel)}
        self.roster, self.input_hashes, self.answer_hashes = [], {}, {}
        self.input_mismatches, self.answer_mismatches = [], []
        self.seen = set()

    def add(self, key, files=None, truth=None, *, error=None):
        row = self.frozen[key]
        if key in self.seen:
            raise ValueError(f"Repeated frozen case {key}")
        self.seen.add(key)
        site = row["site"]
        expected = set(FILES) if site == "1" else set(FILES) - {"site.sdf"}
        if error is None and (set(files or ()) != expected or not all(files.values()) or not truth):
            raise ValueError(f"Incomplete prepared case {key}")
        self.roster.append(dict(target=key, group=row["group"], pocket=row["group"], receptor=row["receptor"],
                                query=row["query"], site=site, occupied=site,
                                status="preparation_failed" if error is not None else "included", error=error or ""))
        if error is not None:
            return
        directory = self.inputs / "inputs" / key
        directory.mkdir(parents=True)
        for name, data in files.items():
            path = directory / name
            path.write_bytes(data)
            sha = digest(path)
            self.input_hashes[str(path.relative_to(self.inputs))] = sha
            if sha != row[name + "_sha256"]:
                self.input_mismatches.append(dict(target=key, file=name, expected=row[name + "_sha256"], actual=sha))
        directory = self.answers / key
        directory.mkdir(parents=True)
        path = directory / "truth.sdf"
        path.write_bytes(truth)
        sha = digest(path)
        self.answer_hashes[str(path.relative_to(self.answers))] = sha
        if sha != row["truth_sha256"]:
            self.answer_mismatches.append(dict(target=key, file="truth.sdf", expected=row["truth_sha256"], actual=sha))

    def finish(self):
        if self.seen != set(self.frozen):
            raise ValueError(f"Missing {len(set(self.frozen) - self.seen)} frozen cases")
        self.roster.sort(key=lambda row: row["target"])
        with (self.inputs / "roster.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(self.roster[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(self.roster)
        self.input_hashes["roster.csv"] = digest(self.inputs / "roster.csv")
        write_json(self.inputs / "input-manifest.json", self.input_hashes)
        write_json(self.answers / "answer-manifest.json", self.answer_hashes)
        failures = sum(row["status"] != "included" for row in self.roster)
        summary = dict(panel=self.panel, cases=len(self.roster), preparation_failures=failures,
                       source_sha256=self.source_digests, rdkit=rdBase.rdkitVersion, numpy=np.__version__,
                       input_hash_mismatches=len(self.input_mismatches), answer_hash_mismatches=len(self.answer_mismatches))
        write_json(self.inputs / "preparation.json", dict(summary, hash_mismatches=self.input_mismatches,
                                                            exact_historical_inputs=not failures and not self.input_mismatches))
        write_json(self.answers / "verification.json", dict(panel=self.panel, cases=len(self.roster),
                   hash_mismatches=self.answer_mismatches, exact_historical_answers=not failures and not self.answer_mismatches))
        return summary


def prepare_panel(panel, args, source_digests, prepare):
    if rdBase.rdkitVersion != "2023.09.5":
        raise ValueError("Use RDKit 2023.09.5 to reproduce the original preparation")
    inputs, answers = args.inputs.resolve(), args.answers.resolve()
    if (inputs.exists() or answers.exists() or inputs == answers or inputs in answers.parents or answers in inputs.parents):
        raise ValueError("Choose two separate new directories for inference inputs and reference poses")
    inputs.parent.mkdir(parents=True, exist_ok=True)
    answers.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".original-inputs-", dir=inputs.parent) as a, TemporaryDirectory(
            prefix=".original-answers-", dir=answers.parent) as b:
        staged_inputs, staged_answers = Path(a) / "inputs", Path(b) / "answers"
        staged_inputs.mkdir()
        staged_answers.mkdir()
        writer = PreparedPanel(panel, staged_inputs, staged_answers, source_digests)
        prepare(writer)
        summary = writer.finish()
        staged_inputs.rename(inputs)
        staged_answers.rename(answers)
    print(json.dumps(summary, indent=2))
    return int(bool(summary["preparation_failures"] or (args.require_exact and
               (summary["input_hash_mismatches"] or summary["answer_hash_mismatches"]))))

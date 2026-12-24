"""Join verified single-host worker receipts to a full panel of scored first poses."""

import argparse
import csv
from hashlib import sha256
import json
import math
import re
from pathlib import Path
from tempfile import TemporaryDirectory

from .cpu.audit import audit_worker, frozen_inputs, inventory_digest, portable_command, require, valid_sha
from .cpu.launch import METHODS
from .evaluate import AUDIT_FIELDS, FIELDS, validate_roster
from .leaderboard.model import read_rows
from .run import digest

TRACE = ("logical_cpu", "engine_order", "command_sha256", "prediction_sha256", "receipt_sha256", "failure_detail")
CONVERSION = ("case", "status", "seconds", "receptor_preparation", "protein_sha256", "query_sha256",
              "receipt_sha256", "protein_content_sha256")


def write_csv(path, fields, records):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def installation(path):
    """Keep executable hashes and normalized version numbers. Drop local paths and host names."""
    data = json.loads(path.read_text())
    names = ("vina", "qvina2", "smina", "gnina", "obabel")
    wanted = {"tools/" + k for k in names}
    wanted.update({"assets/gnina-1.3.3", "assets/vina-1.2.7", "assets/qvina-source.tar.gz", "bin/smina"})
    files = {"/".join(Path(k).parts[-2:]): v for k, v in data["sha256"].items()}
    require(wanted <= files.keys() and all(valid_sha(files[k]) for k in wanted), "Missing software fingerprints")
    versions = {}
    for name in names:
        match = re.search(r"\b[vV]?(\d+\.\d+(?:\.\d+)?)\b", data["versions"][name])
        require(match is not None, f"Unknown version string for {name}")
        versions[name] = match.group(1)
    packages = {}
    for line in data["versions"]["python"].splitlines():
        # Ignore machine-specific records such as packages installed from a local URL.
        match = re.fullmatch(r"(rdkit|numpy|pillow|scipy|gemmi|meeko)==([0-9.]+)", line, re.I)
        if match:
            packages[match.group(1).lower()] = match.group(2)
    require(re.fullmatch(r"\d+\.\d+\.\d+", data["python"]), "Unexpected Python version")
    return dict(bootstrap_sha256=digest(path), versions=versions, python=data["python"],
                preparation=packages, sha256={k: files[k] for k in sorted(wanted)})


def publish_installation(directory, temporary, bootstrap):
    """Concurrent panel jobs on the same host must agree on the software."""
    target = directory / "software.json"
    path = temporary / "software.json"
    path.write_text(json.dumps(installation(bootstrap), sort_keys=True, indent=2) + "\n")
    try:
        target.hardlink_to(path)
    except FileExistsError:
        require(target.read_bytes() == path.read_bytes(), "Different installations in one evidence directory")


def detail(result, score, path):
    """Use a limited vocabulary. Never publish worker log text or exception paths."""
    if not result["attempted"]:
        return "conversion"
    if result["status"] == 124:
        return "timeout"
    if result["status"] == 126:
        return "no_output"
    if result["status"] != 0:
        log = path.parent / "log"
        if log.is_file():
            text = log.read_text(errors="replace")[-4096:]
            if re.search(r"['\"](?:G|CG)[0-9]+['\"] is not a valid AutoDock type", text):
                return "pdbqt_ring_type"
            if "is not a valid AutoDock type" in text:
                return "other_atom_type"
        return "nonzero_exit"
    if score["evaluation_error"] or not score["rmsd_angstrom"]:
        return "unscored"
    return ""


def join_score(score, result, path):
    """A score cannot change the method, hardware, status, or elapsed time."""
    identity = score["case"], score["engine"], score["cpu"], int(score["status"])
    expected = result["target"], result["engine"], result["cpu_model"], result["status"]
    require(identity == expected, f"Score does not describe the audited launch: {identity}")
    seconds = float(score["seconds"]) if score["seconds"] else None
    require(seconds == result["seconds"], f"Invocation time changed: {identity}")
    row = {name: score[name] for name in FIELDS + AUDIT_FIELDS}
    row.update(logical_cpu=result["logical_cpu"], engine_order=result["engine_order"],
               command_sha256=inventory_digest(portable_command(result["command"])) if result["attempted"] else "",
               prediction_sha256=result.get("prediction_sha256", ""), receipt_sha256=digest(path),
               failure_detail=detail(result, score, path))
    return row


def receptor_content(data, key):
    """Ignore only the source directory in Open Babel's PDBQT name remarks."""
    tail = rb"inputs/" + re.escape(key.encode()) + rb"/protein\.pdb"
    pattern = rb"(?m)^REMARK  Name = [^\r\n]*/(" + tail + rb")(?=\r?$)"
    return sha256(re.sub(pattern, rb"REMARK  Name = \1", data)).hexdigest()


def conversion(worker, key):
    path = worker / "pdbqt" / key / "preparation.json"
    receipt = json.loads(path.read_text())
    elapsed = receipt["seconds"]
    require(math.isfinite(elapsed) and elapsed >= 0, f"Invalid preparation time: {key}")
    outputs = receipt.get("outputs", {})
    content = ""
    if "protein.pdbqt" in outputs:
        protein = (path.parent / "protein.pdbqt").read_bytes()
        require(sha256(protein).hexdigest() == outputs["protein.pdbqt"], f"Receptor changed for {key}")
        content = receptor_content(protein, key)
    return dict(case=key, status=receipt["status"], seconds=elapsed,
                receptor_preparation=receipt.get("receptor_preparation", ""),
                protein_sha256=outputs.get("protein.pdbqt", ""),
                query_sha256=outputs.get("query.pdbqt", ""), receipt_sha256=digest(path),
                protein_content_sha256=content)


def collect(inputs, worker, scores, bootstrap, output):
    settings = json.loads((inputs / "panel.json").read_text())
    panel = settings["panel"]
    preparation = "posex" if panel.startswith("posex") else "standard"
    require(settings["preparation"] == preparation, "Wrong conversion settings")
    require(settings.get("repaired", False) == (panel in ("astex", "wierbowski-added")),
            "Expected the common study's input corrections")
    validate_roster(inputs, panel)
    rows, fingerprints = frozen_inputs(inputs / "roster.csv", inputs / "panel.json")
    roster = {row["target"]: row for row in rows}
    keys, _, audit = audit_worker(worker, roster, fingerprints, preparation, None, bootstrap, inputs, True)
    require(set(keys) == roster.keys(), "A single complete panel is required")
    manifest = json.loads((worker / "manifest.json").read_text())
    hardware = manifest["hardware"]
    audit["logical_cpus"] = sorted(map(int, hardware["lanes"]))
    audit["input_inventory_sha256"] = inventory_digest(manifest["inputs"])
    audit["settings"] = {k: manifest[k] for k in ("seed", "threads", "timeout")}
    audit["physical_cores"] = len({tuple(v) for v in hardware["lanes"].values()})
    audit["panel"] = panel
    required = {(key, engine) for key in keys for engine in METHODS}
    rows = []
    for score in read_rows(scores.parent, scores.name):
        pair = score["case"], score["engine"]
        require(pair in required, f"Unknown or duplicate score: {pair}")
        required.remove(pair)
        path = worker / "runs" / pair[0] / pair[1] / "result.json"
        rows.append(join_score(score, json.loads(path.read_text()), path))
    require(not required, f"Missing {len(required)} scores")
    conversions = [conversion(worker, key) for key in sorted(keys)]
    output.mkdir(parents=True, exist_ok=True)
    targets = [Path(f"{panel}.csv"), Path(f"conversion/{panel}.csv"), Path(f"audit/{panel}.json")]
    if any((output / name).exists() for name in targets):
        raise ValueError("Protecting existing study files. Use a new output directory.")
    with TemporaryDirectory(dir=output) as tmp:
        root = Path(tmp)
        for name in targets:
            (root / name).parent.mkdir(parents=True, exist_ok=True)
            (output / name).parent.mkdir(parents=True, exist_ok=True)
        write_csv(root / targets[0], FIELDS + AUDIT_FIELDS + TRACE, rows)
        write_csv(root / targets[1], CONVERSION, conversions)
        (root / targets[2]).write_text(json.dumps(audit, sort_keys=True, indent=2) + "\n")
        publish_installation(output, root, bootstrap)
        for name in targets:
            (output / name).hardlink_to(root / name)
    print(f"Verified {panel}: {len(rows)} outcomes, {len(conversions)} shared conversions")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path, help="Staged inputs for one full panel")
    parser.add_argument("worker", type=Path, help="Single-host output tree including the raw predictions")
    parser.add_argument("scores", type=Path, help="Scorer output with --audit-aromaticity")
    parser.add_argument("--bootstrap", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    collect(args.inputs, args.worker, args.scores, args.bootstrap, args.output)


if __name__ == "__main__":
    main()

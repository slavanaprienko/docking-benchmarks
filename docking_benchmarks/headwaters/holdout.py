"""Judge-side release commitments and label-free prediction receipts."""

from datetime import datetime, timezone
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path
import re
import shlex
import shutil

from .bundle import manifest, validate
from .common import digest, key, ordered, require
from .reader import PoseData, SHA
from .worker import run_settings


def stamp():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def read(path):
    return json.loads(path.read_bytes())


def exclusive(path, data):
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open("x", encoding="utf-8") as f:
        f.write(ordered(data) + "\n")


def suite(atlas):
    # gzip headers and compression level can change across platforms.
    return key(
        *(digest(atlas / (k + ".csv")) for k in ("train", "validation", "test", "folds")),
        sha256(gzip.decompress((atlas / "resources.jsonl.gz").read_bytes())).hexdigest(),
    )


def evaluator_id():
    """Keep the scoring implementation and its environment distinct from the data version."""
    base = Path(__file__).resolve().parent
    return key(
        "headwaters/evaluation/1",
        *(
            digest(base / f)
            for f in (
                "../protocol.py",
                "../poses.py",
                "judge.py",
                "../../environments/scoring-linux-64.txt",
            )
        ),
    )


def declaration(atlas, name, version, fit, environment_sha256, command, seed, workers, timeout):
    """A self-declaration. It records the claim and the approved data, not proof of training history."""
    require(
        all(
            isinstance(s, str) and re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,127}", s)
            for s in (name, version)
        ),
        "Provide a name and version",
    )
    argv = shlex.split(command) if isinstance(command, str) else []
    require(SHA.fullmatch(environment_sha256) and argv and argv[0], "Supply the environment and command")
    require(
        fit in ("train", "unfitted")
        and type(seed) is int
        and type(workers) is int
        and workers >= 1
        and math.isfinite(timeout)
        and timeout > 0,
        "Invalid inference protocol",
    )
    return dict(
        protocol="headwaters/from-scratch/1",
        suite=suite(atlas),
        evaluator=evaluator_id(),
        name=name,
        version=version,
        fit=fit,
        environment_sha256=environment_sha256,
        command=command,
        seed=seed,
        workers=workers,
        timeout=timeout,
        training_manifest=key(manifest(atlas, "train", "training")) if fit == "train" else None,
        validation_manifest=key(manifest(atlas, "validation", "inputs")),
        external_structures=False,
        pretrained_weights=False,
        test_tuning=False,
    )


def candidate(artifact, procedure, atlas):
    """Commit to the entire inference artifact and instructions before handing out test inputs."""
    require(artifact.is_file() and artifact.stat().st_size, "Expected one nonempty model or source archive")
    require(procedure.is_file() and procedure.read_bytes().strip(), "Missing inference procedure")
    try:
        spec = read(procedure)
        fields = ("name", "version", "fit", "environment_sha256", "command", "seed", "workers", "timeout")
        require(spec == declaration(atlas, *(spec[k] for k in fields)), "Unapproved development protocol")
    except (KeyError, TypeError, AttributeError) as e:
        raise ValueError("Invalid development declaration") from e
    return dict(
        artifact=digest(artifact),
        procedure=digest(procedure),
        suite=suite(atlas),
        evaluator=spec["evaluator"],
        name=spec["name"],
        version=spec["version"],
    )


def expected_run(packet, count, procedure):
    spec = read(procedure)
    return run_settings(
        packet, "test", count, shlex.split(spec["command"]), spec["workers"], spec["timeout"]
    )


def issue(atlas, packet, artifact, procedure, registry, output):
    """Custodians keep registry/ and both test packages off the model host."""
    info = candidate(artifact, procedure, atlas)
    with PoseData(packet) as data:
        validate(data, atlas, "test", "inputs")
    require(not output.exists(), "Use a new output path for the release packet")
    ident = key(info["artifact"], info["suite"])
    gate = registry / ident
    execution = expected_run(packet, len(data), procedure)
    receipt = dict(id=ident, **info, issued=stamp(), packet=execution["packet_sha256"], settings=execution)
    edition = registry / "editions" / (key(info["suite"], info["name"], info["version"]) + ".json")
    if edition.exists() or gate.exists():
        raise FileExistsError("This release or artifact has already received inputs")
    gate.mkdir(parents=True, exist_ok=False)
    exclusive(edition, receipt)
    exclusive(gate / "release.json", receipt)
    output.mkdir(parents=True)
    shutil.copyfile(packet, output / "inputs.zip")
    require(digest(output / "inputs.zip") == receipt["packet"], "Incomplete copy")
    exclusive(output / "release.json", receipt)
    return receipt


def check_release(atlas, packet, receipt, artifact, procedure):
    require(artifact and procedure, "Supply the frozen artifact and procedure")
    r = read(receipt)
    info = candidate(artifact, procedure, atlas)
    require(all(r.get(k) == v for k, v in info.items()), "Release artifact, procedure or split changed")
    require(
        r["id"] == key(info["artifact"], info["suite"]) and digest(packet) == r["packet"],
        "Release inputs differ from the commitment",
    )
    return r


def files(folder, allowed):
    """The submitter supplies exactly zero or one SDF per case. Missing cases remain in the roster."""
    require(folder.is_dir() and not folder.is_symlink(), "Use a real prediction folder")
    received = {}
    for path in folder.iterdir():
        if path.name == ".DS_Store":
            continue
        require(
            path.suffix == ".sdf" and path.stem in allowed and path.is_file() and not path.is_symlink(),
            f"Unexpected prediction {path.name}",
        )
        received[path.stem] = digest(path)
    return {k: received.get(k) for k in sorted(allowed)}


def execution(folder, predictions, settings):
    """Validate the logged operation on every case, including all misses."""
    config = folder.parent / "settings.json"
    calls = folder.parent / "calls.jsonl"
    require(
        all(p.is_file() and not p.is_symlink() for p in (config, calls)),
        "Release requires settings.json and calls.jsonl beside the predictions directory",
    )
    require(read(config) == settings, "Run differs from frozen settings")
    seen = set()
    log = calls.read_bytes()
    for line in log.splitlines():
        row = json.loads(line)
        require(
            isinstance(row, dict) and set(row) == {"id", "status", "exit", "seconds", "sha256"},
            "Unexpected call record",
        )
        name, status, code, elapsed = (row[k] for k in ("id", "status", "exit", "seconds"))
        require(name in predictions and name not in seen, "Unknown or duplicate call")
        seen.add(name)
        require(
            type(elapsed) in (int, float) and math.isfinite(elapsed) and elapsed >= 0,
            "Invalid call time",
        )
        require(
            (status == "timeout" and code is None)
            or (
                type(code) is int
                and ((status == "error" and code != 0) or (status in ("ok", "no_output") and code == 0))
            ),
            "Call status and exit code disagree",
        )
        require(
            (status == "ok") == (predictions[name] is not None) and row["sha256"] == predictions[name],
            "Prediction does not match the worker log",
        )
    require(seen == predictions.keys(), "Incomplete worker log")
    return dict(settings=digest(config), calls=sha256(log).hexdigest())


def seal(atlas, inputs, predictions, output, release=None, artifact=None, procedure=None):
    """Seal all predictions before opening labels. A validation receipt cannot unlock a test."""
    with PoseData(inputs, kind="inputs") as data:
        validate(data, atlas, data.role, "inputs")
        require((data.role == "test") == bool(release), "Test predictions require a release commitment")
        commitment = check_release(atlas, inputs, release, artifact, procedure) if release else None
        status = files(predictions, data.rows)
        run = None
        if commitment:
            settings = expected_run(inputs, len(data), procedure)
            require(commitment["settings"] == settings, "Release settings changed")
            run = execution(predictions, status, settings)
        receipt = dict(
            role=data.role,
            suite=suite(atlas),
            evaluator=evaluator_id(),
            packet=digest(inputs),
            release=commitment,
            execution=run,
            predictions=status,
            sealed=stamp(),
        )
        exclusive(output, receipt)
    return sum(v is not None for v in status.values()), len(status)


def confirm(atlas, inputs, folder, seal_path, registry=None):
    """Validate a submission without reading experimental coordinates."""
    receipt = read(seal_path)
    role = receipt["role"]
    require(receipt.get("evaluator") == evaluator_id(), "Different evaluation protocol")
    require(role in ("validation", "test") and suite(atlas) == receipt["suite"], "Wrong suite")
    with PoseData(inputs, kind="inputs") as data:
        validate(data, atlas, role, "inputs")
        require(
            digest(inputs) == receipt["packet"] and files(folder, data.rows) == receipt["predictions"],
            "Predictions or input package changed after sealing",
        )
    if role == "test":
        commit = receipt["release"]
        require(
            registry is not None and isinstance(commit, dict) and SHA.fullmatch(commit["id"]),
            "No release authorization",
        )
        gate = registry / commit["id"]
        require(
            commit == read(gate / "release.json")
            and commit["suite"] == receipt["suite"]
            and commit["evaluator"] == receipt["evaluator"]
            and commit["packet"] == receipt["packet"],
            "Unregistered release",
        )
        require(
            receipt["execution"] == execution(folder, receipt["predictions"], commit["settings"]),
            "Worker log changed after sealing",
        )
        submitted = gate / "submitted.json"
        if submitted.exists():
            require(
                read(submitted)["seal"] == digest(seal_path), "A different submission is already registered"
            )
        else:
            exclusive(submitted, dict(seal=digest(seal_path), received=stamp()))
    else:
        require(receipt["release"] is None and receipt["execution"] is None, "Unexpected test identifier")
    return receipt

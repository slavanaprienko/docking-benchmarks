"""Build clean, separate directories for the developer, validation judge and release custodian."""

from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

from .bundle import validate
from .common import digest, key, require, write_json
from .holdout import suite
from .reader import PoseData

PACKAGES = {
    "train/training.zip": ("development/training.zip", "train", "training"),
    "validation/inputs.zip": ("development/validation.zip", "validation", "inputs"),
    "validation/key.zip": ("judge/validation-key.zip", "validation", "key"),
    "test/inputs.zip": ("release/test-inputs.zip", "test", "inputs"),
    "test/key.zip": ("release/test-key.zip", "test", "key"),
}
TOOLS = ("reader.py", "worker.py", "targets.py", "DEVELOPMENT.md")


def organize(atlas, source, output):
    """Copy only five registered payloads. Unrelated files never pass through."""
    require(not output.exists() and not output.is_symlink(), "Use a fresh destination")
    output.parent.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "handoff"
        stage.mkdir(mode=0o700)
        for host in ("development", "judge", "release", "release/registry"):
            (stage / host).mkdir(mode=0o700)
        records = {}
        for name, (dest, role, kind) in PACKAGES.items():
            src = source / name
            if not src.exists():
                src = src.parent / "packages" / src.name
            require(src.is_file() and not src.is_symlink(), f"Expected a regular file {name}")
            path = stage / dest
            shutil.copyfile(src, path)
            path.chmod(0o600)
            with PoseData(path) as data:
                validate(data, atlas, role, kind)
                records[dest] = dict(
                    role=role, kind=kind, cases=len(data), sha256=digest(path), manifest=key(data.manifest)
                )
        kit = stage / "development"
        approved = {Path(k).name: v for k, v in records.items() if k.startswith("development/")}
        shutil.copyfile(atlas / "folds.csv", kit / "folds.csv")
        approved["folds.csv"] = dict(sha256=digest(kit / "folds.csv"))
        for tool in TOOLS:
            shutil.copyfile(Path(__file__).with_name(tool), kit / tool)
            approved[tool] = dict(sha256=digest(kit / tool))
        write_json(kit / "allowlist.json", dict(suite=suite(atlas), files=approved))
        write_json(stage / "packages.json", dict(suite=suite(atlas), packages=records))
        verify_kit(atlas, kit)
        stage.rename(output)
    return records


def verify_kit(atlas, kit):
    """Check a clean transfer directory against trusted digests, independent of its own index."""
    import json

    index = kit / "allowlist.json"
    require(
        kit.is_dir() and not kit.is_symlink() and index.is_file() and not index.is_symlink(),
        "Expected a regular development kit and index",
    )
    receipt = json.loads(index.read_bytes())
    require(
        set(receipt) == {"suite", "files"} and receipt["suite"] == suite(atlas),
        "Development suite or index fields differ",
    )
    approved = receipt["files"]
    require(
        set(approved) == {*TOOLS, "training.zip", "validation.zip", "folds.csv"}
        and {f.name for f in kit.iterdir()} == {*approved, "allowlist.json"},
        "Unexpected development files",
    )
    require(
        not (kit / "folds.csv").is_symlink()
        and digest(kit / "folds.csv") == digest(atlas / "folds.csv")
        and approved["folds.csv"] == {"sha256": digest(atlas / "folds.csv")},
        "Training folds changed",
    )
    for name in TOOLS:
        require(
            not (kit / name).is_symlink()
            and digest(kit / name) == digest(Path(__file__).with_name(name))
            and approved[name] == {"sha256": digest(kit / name)},
            f"Worker code changed {name}",
        )
    for name, role, kind in [
        ("training.zip", "train", "training"),
        ("validation.zip", "validation", "inputs"),
    ]:
        path = kit / name
        require(not path.is_symlink(), "Unexpected symlink")
        with PoseData(path) as data:
            validate(data, atlas, role, kind)
            require(
                approved[name]
                == dict(
                    role=role, kind=kind, cases=len(data), sha256=digest(path), manifest=key(data.manifest)
                ),
                f"Unexpected {name} receipt",
            )

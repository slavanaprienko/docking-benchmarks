"""Build, inspect and score the Headwaters pose splits. Run on the data custodian's host."""

import argparse
import json
from pathlib import Path

from . import audit, bundle, holdout
from .common import FROZEN, ROLES, digest, require
from .reader import PoseData


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--atlas", type=Path, default=FROZEN, help="frozen evidence directory")
    sub = p.add_subparsers(dest="command", required=True)

    def command(name, label, *args):
        cmd = sub.add_parser(name, help=label)
        for arg in args:
            if arg == "role":
                cmd.add_argument(arg, choices=ROLES)
            else:
                cmd.add_argument(arg, type=Path)
        return cmd

    command("status", "show case and protein group counts")
    cmd = command("exposure", "audit prior PDB inventories against both sides of each case", "directory")
    cmd.add_argument(
        "--verify", action="store_true", help="also reproduce the six frozen inventory digests"
    )
    cmd = command("check", "recount all overlaps, quality checks and dispositions")
    cmd.add_argument(
        "--replay", action="store_true", help="also reassign families and regenerate all rosters"
    )
    command("verify", "verify every byte and compare a package to the frozen split", "package")
    command("handoff", "separate deployment directories from three role folders", "source", "output")
    command("check-kit", "verify a clean developer directory before transfer", "directory")
    command("certify", "verify atom maps and label bounds in the custodian packages", "directory")
    command(
        "freeze", "derive decisions, rosters, audit report and historical ledger from prepared evidence"
    )
    command("compare-snapshot", "compare a rebuilt atlas with the committed evidence")
    cmd = command("prepare", "rebuild a single role on the data host", "role", "output")
    cmd.add_argument("--workers", type=int, default=1)
    cmd.add_argument("--downloads", type=int, default=4, choices=range(1, 9))
    cmd.add_argument("--raw", type=Path, help="local CIF and CCD cache")
    cmd.add_argument("--offline", action="store_true", help="only use the local cache")
    cmd.add_argument("--added", type=Path, help="existing curated extension directory on the data host")
    cmd.add_argument("--inputs", type=Path, default=Path("work/inputs"))
    cmd.add_argument("--posex", type=Path, default=Path("sources/posex_set.zip"))
    cmd.add_argument("--tide", type=Path, default=Path("build/tide-answers"))
    cmd.add_argument("--wierbowski", type=Path, default=Path("work/wierbowski-added-answers"))
    cmd = command("pack", "assemble packages from prepared structures", "role", "structures", "output")
    cmd.add_argument("--added", type=Path)
    cmd = command(
        "plan", "record the from-scratch data declaration and fixed settings", "environment", "output"
    )
    for flag in ("name", "version", "invocation"):
        cmd.add_argument("--" + flag, required=True)
    cmd.add_argument("--fit", choices=("train", "unfitted"), required=True)
    cmd.add_argument("--seed", type=int, required=True)
    cmd.add_argument("--timeout", type=float, default=300.0)
    cmd.add_argument("--workers", type=int, default=1)
    cmd.add_argument(
        "--attest",
        action="store_true",
        required=True,
        help="affirm train-only fitting, validation-only selection, no external structures, "
        "no pretrained weights and no test-driven tuning",
    )
    command(
        "issue",
        "commit artifacts and issue a release-only input package",
        "inputs",
        "artifact",
        "procedure",
        "registry",
        "output",
    )
    command("compare", "measure paired validation gains, second minus first", "before", "after")
    cmd = command(
        "seal", "fingerprint a directory of first-pose predictions", "inputs", "predictions", "receipt"
    )
    for name in ("release", "artifact", "procedure"):
        cmd.add_argument("--" + name, type=Path, help="required for release tests")
    cmd = command(
        "score",
        "evaluate a sealed submission with the pinned judge",
        "inputs",
        "answers",
        "predictions",
        "receipt",
        "output",
    )
    cmd.add_argument("--workers", type=int, default=1)
    cmd.add_argument("--registry", type=Path, help="custodian's release ledger for test submissions")
    return p


def check_snapshot(path):
    """No external files needed for a copy of the published atlas in a checkout."""
    if path.resolve() != FROZEN.resolve():
        return
    directory = FROZEN.parents[1]
    expected = {r for r in path.iterdir() if r.suffix in {".csv", ".json", ".gz"}}
    for line in (directory / "SHA256SUMS").read_text().splitlines():
        fingerprint, relative = line.split("  ", 1)
        if relative.startswith("datasets/headwaters/") or relative == "datasets/metadata/entries.csv":
            file = directory / relative
            require(file.is_file() and digest(file) == fingerprint, f"Evidence mismatch for {relative}")
            expected.discard(file)
    require(not expected, "Unregistered atlas files")


def status(root):
    sizes = json.loads((root / "sizes.json").read_bytes())
    print("Suite", holdout.suite(root))
    print("Evaluator", holdout.evaluator_id())
    print("Role          Cross  Groups  Redock  Groups  Total")
    for role in ROLES:
        s = sizes["roles"][role]
        cross, control = s["cross"], s["redock"]
        print(
            f"{role:<12}{cross['cases']:7,}{cross['groups']:8,}{control['cases']:8,}"
            f"{control['groups']:8,}{s['all']['cases']:7,}"
        )


def main(argv=None):
    a = parser().parse_args(argv)
    path = a.atlas
    if a.command == "freeze":
        from .selection import selected

        require(path.resolve() != FROZEN.resolve(), "Freeze into a new staging directory")
        for filename in (
            "audit.json",
            "AUDIT.md",
            "legacy.csv",
            "folds.csv",
            "sizes.json",
            *(k + ".csv" for k in ROLES),
        ):
            require(not (path / filename).exists(), "Use an unassigned staging directory")
        selected(path, path)
        audit.generate(path, path)
        status(path)
        return
    check_snapshot(path)
    if a.command == "check":
        report = audit.verify(path, replay=a.replay)
        print("Verified all rosters and", len(report["comparisons"]), "overlap comparisons")
        status(path)
    elif a.command == "compare-snapshot":
        check_snapshot(FROZEN)

        def evidence(d):
            return {
                p.name: audit.file_digest(p) for p in d.iterdir() if p.suffix in {".gz", ".json", ".csv"}
            }

        frozen, current = evidence(FROZEN), evidence(path)
        changed = sorted(k for k in frozen.keys() | current.keys() if frozen.get(k) != current.get(k))
        require(not changed, f"Snapshot differs in {changed}")
        print("Reproduced", len(frozen), "evidence files")
    elif a.command == "status":
        status(path)
    elif a.command == "exposure":
        from .exposure import audit as check_exposure

        print(json.dumps(check_exposure(path, a.directory, a.verify), indent=2))
    elif a.command == "verify":
        with PoseData(a.package) as data:
            bundle.validate(data, path, data.role, data.kind)
            print(data.role, data.kind, len(data), digest(a.package))
    elif a.command == "handoff":
        from .handoff import organize

        for dest, r in organize(path, a.source, a.output).items():
            print(dest, r["cases"], r["sha256"])
    elif a.command == "check-kit":
        from .handoff import verify_kit

        verify_kit(path, a.directory)
        print("Verified the development kit")
    elif a.command == "certify":
        from .certify import certify

        print(json.dumps(certify(path, a.directory), indent=2))
    elif a.command == "prepare":
        from .rebuild import build

        build(a)
    elif a.command == "pack":
        bundle.write(path, a.role, a.structures, a.added, a.output)
    elif a.command == "plan":
        require(a.environment.is_file() and a.environment.stat().st_size, "Empty environment lock")
        info = holdout.declaration(
            path,
            a.name,
            a.version,
            a.fit,
            digest(a.environment),
            a.invocation,
            a.seed,
            a.workers,
            a.timeout,
        )
        holdout.exclusive(a.output, info)
    elif a.command == "issue":
        result = holdout.issue(path, a.inputs, a.artifact, a.procedure, a.registry, a.output)
        print("Issued release", result["id"])
    elif a.command == "seal":
        n, total = holdout.seal(
            path, a.inputs, a.predictions, a.receipt, a.release, a.artifact, a.procedure
        )
        print(f"Sealed {n:,}/{total:,} predictions, {total - n:,} missing")
    elif a.command == "score":
        from .judge import score

        result = score(path, a.inputs, a.answers, a.predictions, a.receipt, a.output, a.workers, a.registry)
        print(json.dumps(result, indent=2))
    elif a.command == "compare":
        from .compare import compare

        print(json.dumps(compare(path, a.before, a.after), indent=2))


if __name__ == "__main__":
    main()

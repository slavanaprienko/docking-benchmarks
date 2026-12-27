"""Reconstitute one frozen role without regenerating the split or fitting an engine."""

from .acquire import fetch
from .bundle import read_role, write
from .common import index, records, require, write_rows


def plan(atlas, role):
    rows = read_role(atlas, role)
    required = {row[field] for row in rows for field in ("query_unit", "receptor_unit")}
    extras = {k for k in required if "/" in k}
    require(not extras or role == "train", "Only training may consume historical additions")
    names = required - extras
    sources = index(records(atlas / "sources.jsonl.gz"), "pdb")
    candidates = index(records(atlas / "candidates.jsonl.gz"), "pdb")
    observed = index(records(atlas / "decisions.jsonl.gz"), "id")
    require(all(observed[k]["role"] == role for k in required), "Unassigned or mixed structure")
    entries = []
    for p in sorted(names):
        row = candidates[p]
        require(sources[p]["ccd"] == row["ccd"], "Component and provenance disagree")
        entries.append(dict(row, **sources[p]))
    return entries, extras


def build(a):
    from .structures import run

    entries, extras = plan(a.atlas, a.role)
    require(a.workers > 0 and not a.output.exists(), "Use a positive worker count and a new destination")
    if extras and not a.added:
        require(
            a.posex.is_file() and a.inputs.is_dir() and a.wierbowski.is_dir() and a.tide.is_dir(),
            "Stage the three added panels or supply the separate registered --added directory",
        )
    a.output.mkdir(parents=True, mode=0o700)
    units = a.output / "units.jsonl.gz"
    write_rows(units, entries)
    raw = a.raw or a.output / "raw"
    print(a.role, len(entries), "PDB structures plus", len(extras), "registered additions", flush=True)
    fetch(entries, raw, a.downloads, offline=a.offline, registry=a.output)
    out = a.output / "structures"
    run(units, raw, out, a.workers)
    actual = index(records(out / "structures.jsonl.gz"), "pdb")
    frozen = index(records(a.atlas / "structures.jsonl.gz"), "pdb")
    require(actual.keys() == {r["pdb"] for r in entries}, "Incomplete structure rebuild")
    for p, result in actual.items():
        require(
            result.get("files") == frozen[p]["files"],
            f"Preparation mismatch for {p}. Check the Linux lock.",
        )
    additions = a.added
    if extras and additions is None:
        from . import added

        additions = a.output / "extensions"
        answers = {"tide-added": a.tide, "wierbowski-added": a.wierbowski}
        added.run(a.atlas, a.inputs, answers, a.posex, additions, only=extras)
    write(a.atlas, a.role, out, additions, a.output / "packages")

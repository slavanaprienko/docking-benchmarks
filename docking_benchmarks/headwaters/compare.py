"""Paired, family-resampled validation comparisons with fixed missing-case denominators."""

from collections import Counter, defaultdict
import json

from ..protocol import FLAGS, classify
from .bundle import read_role
from .common import digest, index, require, table
from .holdout import evaluator_id, suite
from .judge import intervals


def validation(atlas, directory, roster):
    path = directory / "validation.csv"
    summary = json.loads((directory / "result.json").read_bytes())
    require(
        summary["role"] == "validation"
        and summary["suite"] == suite(atlas)
        and summary.get("evaluator") == evaluator_id()
        and summary["per_case_sha256"] == digest(path),
        "Different split or scoring procedure, release data or changed results",
    )
    rows = index(table(path), "id")
    require(rows.keys() == roster.keys(), "Different validation roster")
    hits = {}
    for name, r in rows.items():
        require(r["status"] in ("missing", "evaluation_error", "scored"), "Unknown outcome")
        if r["status"] == "scored":
            require(all(r[k] in ("True", "False") for k in FLAGS), "Incomplete checks")
            _, ok = classify(float(r["rmsd"]) if r["rmsd"] else None, {k: r[k] == "True" for k in FLAGS})
        else:
            ok = False
        require(str(ok) == r["valid_2A"], "Disagreement between hit status and checks")
        hits[name] = int(ok)
    return hits


def paired(roster, left, right):
    """Signed gain of the second method. Cases can never move independently of their families."""
    require(roster.keys() == left.keys() == right.keys(), "Unpaired comparison")
    result = {}
    for kind in ("cross", "redock"):
        groups = defaultdict(list)
        for name, r in roster.items():
            if r["task"] == kind:
                groups[r["group"]].append(right[name] - left[name])
        require(groups, "Missing validation task")
        pairs = [(sum(g), len(g)) for _, g in sorted(groups.items())]
        micro, macro = intervals(pairs)
        deltas = Counter(d for values in groups.values() for d in values)
        result[kind] = dict(
            cases=deltas.total(),
            gained=deltas[1],
            lost=deltas[-1],
            groups=len(pairs),
            delta_family_macro=round(sum(n / d for n, d in pairs) / len(pairs), 6),
            delta_case_rate=round((deltas[1] - deltas[-1]) / deltas.total(), 6),
            delta_family_macro_95=macro,
            delta_case_rate_95=micro,
        )
    return result


def compare(atlas, before, after):
    roster = index(read_role(atlas, "validation"), "id")
    return paired(roster, validation(atlas, before, roster), validation(atlas, after, roster))

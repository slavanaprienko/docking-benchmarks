"""Independent evaluation of all frozen cases. Test results leave the judge in aggregate only."""

from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import json
import multiprocessing as mp
from pathlib import Path
import random
from tempfile import TemporaryDirectory

from ..poses import make_evaluator, score_pose
from ..protocol import FLAGS, classify
from .bundle import validate
from .common import digest, require, write_json, write_table
from .holdout import confirm, exclusive, stamp
from .reader import PoseData
from .resources import sha


@lru_cache(maxsize=1)
def worker(inputs, answers):
    return PoseData(inputs, kind="inputs"), PoseData(answers, kind="key"), make_evaluator()


def single(task):
    case, fingerprint, folder, inputs, answers = task
    result = dict(id=case, status="missing", rmsd=None, valid_2A=False, valid_1A=False)
    if fingerprint is None:
        return result
    left, right, evaluator = worker(inputs, answers)
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        raw = (folder / (case + ".sdf")).read_bytes()
        require(sha(raw) == fingerprint, "Prediction changed during scoring")
        for field in ("protein.pdb", "query.sdf", "box.json"):
            (root / field).write_bytes(left.read(case, field))
        (root / "truth.sdf").write_bytes(right.read(case, "truth.sdf"))
        pred = root / "prediction_input.sdf"
        pred.write_bytes(raw)
        try:
            res = score_pose(evaluator, root, pred, root / "truth.sdf")
        except (
            OSError,
            ValueError,
            RuntimeError,
            IndexError,
            KeyError,
            AssertionError,
            TypeError,
            OverflowError,
            StopIteration,
        ) as e:
            result.update(status="evaluation_error", error=type(e).__name__)
            return result
    rmsd, checks = res["rmsd"], res["flags"]
    _, joint = classify(rmsd, checks)
    result.update(status="scored", rmsd=rmsd, valid_2A=joint, valid_1A=joint and rmsd <= 1.0, **checks)
    return result


def intervals(group_totals, draws=10000):
    """Bootstrap families once for both case-weighted and family-weighted rates."""
    if len(group_totals) < 2:
        return None, None
    rng = random.Random(17)
    micro, macro = [], []
    for _ in range(draws):
        chosen = rng.choices(group_totals, k=len(group_totals))
        micro.append(sum(g[0] for g in chosen) / sum(g[1] for g in chosen))
        macro.append(sum(h / n for h, n in chosen) / len(chosen))

    def bounds(values):
        values.sort()
        return [round(values[int(p * draws)], 6) for p in (0.025, 0.975)]

    return bounds(micro), bounds(macro)


def summary(results, roster):
    require(
        len(results) == len(roster) and {r["id"] for r in results} == roster.keys(),
        "Every registered case must have one result",
    )
    out = {}
    for kind in ("cross", "redock"):
        part = [r for r in results if roster[r["id"]]["task"] == kind]
        require(part, f"Missing {kind} stratum")
        groups = defaultdict(list)
        for r in part:
            groups[roster[r["id"]]["group"]].append(r)
        pairs = [(sum(v["valid_2A"] for v in g), len(g)) for _, g in sorted(groups.items())]
        hits = sum(v[0] for v in pairs)
        micro, macro = intervals(pairs)
        out[kind] = dict(
            cases=len(part),
            groups=len(pairs),
            valid_2A=hits,
            valid_1A=sum(r["valid_1A"] for r in part),
            valid_2A_rate=round(hits / len(part), 6),
            family_macro_2A=round(sum(h / n for h, n in pairs) / len(pairs), 6),
            group_bootstrap_95=micro,
            family_macro_95=macro,
            status=dict(Counter(r["status"] for r in part)),
        )
    return out


def score(atlas, inputs, answers, predictions, receipt, output, workers, registry=None):
    require(not output.exists(), f"Output path exists {output}")
    require(workers > 0, "Use at least one worker")
    make_evaluator()  # Fail on an unpinned environment before accepting predictions.
    submission = confirm(atlas, inputs, predictions, receipt, registry)
    role = submission["role"]
    with PoseData(answers, kind="key") as payload:
        validate(payload, atlas, role, "key")
        roster = payload.rows
    items = [(name, submission["predictions"][name], predictions, inputs, answers) for name in roster]
    with ProcessPoolExecutor(workers, mp_context=mp.get_context("spawn")) as pool:
        results = list(pool.map(single, items, chunksize=2))
    result = dict(
        role=role,
        seal=digest(receipt),
        suite=submission["suite"],
        evaluator=submission["evaluator"],
        measured=stamp(),
        tasks=summary(results, roster),
    )
    if role == "test":
        release = submission["release"]
        result["release"] = release["id"]
        result["artifact"] = release["artifact"]
        gate = registry / result["release"]
        if (gate / "result.json").exists():
            previous = json.loads((gate / "result.json").read_bytes())
            require(
                previous["seal"] == result["seal"] and previous["tasks"] == result["tasks"],
                "Scoring disagrees with the recorded result",
            )
            result = previous
        else:
            exclusive(gate / "result.json", result)
    else:
        fields = ("id", "status", "rmsd", "valid_2A", "valid_1A", "error", *FLAGS)
        write_table(output / "validation.csv", results, fields)
        result["per_case_sha256"] = digest(output / "validation.csv")
    write_json(output / "result.json", result)
    return result

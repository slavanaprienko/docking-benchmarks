"""Custodian-only molecular round trip through the actual portable packages."""

from contextlib import ExitStack
import json
import math

from .bundle import validate
from .common import require
from .handoff import verify_kit
from .holdout import suite
from .reader import PoseData
from .targets import map_coordinates


def certify(atlas, root):
    from rdkit import rdBase

    require(rdBase.rdkitVersion == "2023.09.5", "Use the registered preparation environment")
    kit = root / "development"
    verify_kit(atlas, kit)
    result = {}
    for role, packet, labels in (
        ("train", kit / "training.zip", None),
        ("validation", kit / "validation.zip", root / "judge/validation-key.zip"),
        ("test", root / "release/test-inputs.zip", root / "release/test-key.zip"),
    ):
        with ExitStack() as stack:
            inputs = stack.enter_context(PoseData(packet))
            answers = stack.enter_context(PoseData(labels)) if labels else inputs
            validate(inputs, atlas, role, "inputs" if labels else "training")
            if labels:
                validate(answers, atlas, role, "key")
            else:
                for fold in range(1, 6):
                    inputs.fold(kit / "folds.csv", fold)
            require(answers.rows.keys() == inputs.rows.keys(), "Unpaired answers")
            seen = set()
            atoms = 0
            for case in inputs:
                x = inputs.read(case, "query.sdf")
                y = answers.read(case, "truth.sdf")
                ids, coords = map_coordinates(x, y)
                require(x != y and x.count(b"$$$$") == 1 and y.count(b"$$$$") == 1, "Invalid molecule file")
                atoms += len(ids)
                center, size = json.loads(inputs.read(case, "box.json"))
                require(
                    len(center) == len(size) == 3
                    and min(size) > 0
                    and all(map(math.isfinite, center + size)),
                    "Invalid box",
                )
                require(
                    all(abs(p[i] - center[i]) <= 0.5 * size[i] + 1.001 for i in range(3) for p in coords),
                    "Label outside the admitted box tolerance",
                )
                rec = inputs.rows[case]["files"]["protein.pdb"]
                if rec not in seen:
                    p = inputs.read(case, "protein.pdb").splitlines()
                    require(
                        len(p) >= 31
                        and p[-1] == b"END"
                        and all(line.startswith((b"ATOM  ", b"HETATM", b"TER   ")) for line in p[:-1]),
                        "Unexpected receptor records",
                    )
                    seen.add(rec)
            result[role] = dict(cases=len(inputs), unique_proteins=len(seen), heavy_atoms=atoms)
    return dict(suite=suite(atlas), rdkit=rdBase.rdkitVersion, roles=result)

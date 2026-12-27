"""Turn eligible historical extensions into training examples, never release cases."""

from collections import Counter
from io import BytesIO
import argparse
import json
from pathlib import Path
from zipfile import ZipFile

import gemmi
import numpy as np
from rdkit import Chem

from ..ccd import place
from ..evaluate import POSEX_SHA256
from ..fingerprints import check_inputs, reference_hashes
from ..independent.prepare_expansion import alpha
from ..quality.frames import transform
from .common import DATA, digest, index, panels, records, require, write_rows
from .chemistry import features
from .structures import Rejected, check, sdf


def targets(panel, case, source, answers, archive, members, hashes):
    if panel == "posex-added":
        names = members[case]
        proteins = [archive.read(names[k]) for k in ("protein", "reference_protein")]
        require(proteins[0] == (source / "protein.pdb").read_bytes(), "Wrong PoseX receptor")
        receptor, reference = (alpha(gemmi.read_pdb_string(p)[0]) for p in proteins)
        # A single protein fit is fixed before any prediction. The historical evaluation
        # keeps its separate, per-prediction PyMOL alignment and is unchanged.
        fit = transform(reference, receptor)
        check(fit is not None and fit[0] <= 2.0, "alignment")
        raw = archive.read(names["references"])
    else:
        fit = None
        path = answers[panel] / case / "truth.sdf"
        require(digest(path) == hashes[case], f"Wrong reference {case}")
        raw = path.read_bytes()
    query = Chem.MolFromMolFile(str(source / "query.sdf"))
    check(query is not None, "query")
    expected = features(query)
    expected_graph = Chem.MolToSmiles(query)
    center, size = np.array(json.loads((source / "box.json").read_bytes()))
    choices = []
    for ref in Chem.ForwardSDMolSupplier(BytesIO(raw)):
        if ref is None or features(ref)["connectivity"] != expected["connectivity"]:
            continue
        if Chem.MolToSmiles(ref) != expected_graph:
            continue
        if fit is not None:
            err, rot, shift = fit
            ref = place(ref, ref.GetConformer().GetPositions() @ rot + shift)
        xyz = ref.GetConformer().GetPositions()
        if not np.isfinite(xyz).all() or np.any(np.abs(xyz - center) > size / 2 + 1.0):
            continue
        choices.append(sdf(ref))
    check(choices, "reference_graph_or_box")
    return b"".join(choices), None if fit is None else round(fit[0], 5)


def run(atlas, inputs, answers, posex, output, only=None):
    if isinstance(answers, Path):
        answers = {p: answers / p for p in ("tide-added", "wierbowski-added")}
    require(digest(posex) == POSEX_SHA256, "PoseX reference archive differs")
    require(not output.exists(), "Use a new destination")
    output.mkdir(parents=True)
    audit = index(records(atlas / "screen.jsonl.gz"), "id")
    refs = reference_hashes()
    entries = json.loads((DATA / "added/posex/candidates.json").read_text())
    members = {r["key"]: r["members"] for r in entries}
    logs = []
    with ZipFile(posex) as archive:
        for r in panels():
            panel, case = r["panel"], r["case"]
            name = f"{panel}/{case}"
            if only is not None and name not in only:
                continue
            if name not in audit or audit[name]["exclusions"]:
                continue
            entry = inputs / panel
            check_inputs(
                entry, panel, [{"target": case, "status": "included"}], repaired=panel == "wierbowski-added"
            )
            src = entry / "inputs" / case
            try:
                labels, error = targets(panel, case, src, answers, archive, members, refs)
            except Rejected as exc:
                logs.append(dict(id=name, status=str(exc)))
                continue
            dest = output / name
            dest.mkdir(parents=True)
            (dest / "native.sdf").write_bytes(labels)
            for f in ("protein.pdb", "query.sdf", "box.json"):
                (dest / f).write_bytes((src / f).read_bytes())
            logs.append(
                dict(
                    id=name,
                    pdb=name,
                    status="pass",
                    fit=error,
                    references=labels.count(b"$$$$"),
                    files={p.name: digest(p) for p in dest.iterdir()},
                )
            )
    if only is not None:
        require(
            {r["id"] for r in logs if r["status"] == "pass"} == set(only),
            "Rebuilt additions differ from the assigned set",
        )
    write_rows(output / "structures.jsonl.gz", logs)
    print(Counter((r["id"].split("/")[0], r["status"]) for r in logs))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("atlas", "inputs", "posex", "output"):
        parser.add_argument(k, type=Path)
    parser.add_argument("--tide", type=Path, default=Path("build/tide-answers"))
    parser.add_argument("--wierbowski", type=Path, default=Path("work/wierbowski-added-answers"))
    args = parser.parse_args()
    run(
        args.atlas,
        args.inputs,
        {"tide-added": args.tide, "wierbowski-added": args.wierbowski},
        args.posex,
        args.output,
    )

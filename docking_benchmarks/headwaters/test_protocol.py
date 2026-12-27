"""Offline tests for data boundaries, package contents, receipts and scoring."""

from collections import defaultdict
from copy import deepcopy
from itertools import permutations
import os
from pathlib import Path
import shlex
from subprocess import check_output
import sys
from tempfile import TemporaryDirectory
import unittest
from zipfile import ZipFile

from . import audit, bundle, holdout, judge
from .catalog import quality
from .chemistry import Chemistry, similar
from .common import ROLES, components, endpoints, index, key, ordered, records, write_rows, write_table
from .frames import project
from .partition import assign_groups, group_keys, protein_conflicts
from .reader import INPUTS, PoseData
from .resources import anonymous_query, bounds, sha
from .selection import weights
from .sequences import related
from .worker import run_one


def ligand(bits=7, scaffold=""):
    return dict(parent=str(bits), connectivity=f"graph{bits}", scaffold=scaffold, fp=f"{bits:x}")


class SplitTests(unittest.TestCase):
    def test_exposure_inventory(self):
        from .exposure import audit as check_prior, history
        from .common import panels

        with TemporaryDirectory() as temp:
            root = Path(temp)
            files = root / "history"
            files.mkdir()
            ids = files / "prior.txt"
            ids.write_text("1abc\n1ABC\n 1Def\n")
            previous, names = history({"1ABC", "4XYZ"}, files)
            self.assertEqual(names, {"1ABC", "1DEF"})
            self.assertEqual(previous["candidates"], ["1ABC"])
            secondary = files / "historical.txt"
            known = panels()[0]["receptor"]
            secondary.write_text(known + "\n")
            extra, _ = history({"1ABC", "4XYZ"}, files)
            self.assertEqual(extra["sources"]["historical"]["historical"], [known])
            secondary.unlink()
            (root / "prior.json").write_text(ordered(previous))
            write_rows(root / "candidates.jsonl.gz", [dict(pdb=x) for x in ["1ABC", "4XYZ"]])
            for role in ROLES:
                pdb = "4XYZ" if role == "test" else "1ABC"
                write_table(root / (role + ".csv"), [dict(query="9ABC", receptor=pdb, query_unit="9ABC")])
            self.assertEqual(check_prior(root, files, True)["shared_entries"]["train"], 1)
            ids.write_text("4XYZ\n")
            self.assertRaisesRegex(ValueError, "ledger differs", check_prior, root, files, True)
            self.assertRaisesRegex(ValueError, "release-test", check_prior, root, files)
            ids.write_text("invalid id\n")
            self.assertRaisesRegex(ValueError, "Invalid PDB list", check_prior, root, files)

    def test_retired_endpoints_and_duplicate_aliases(self):
        self.assertEqual(
            endpoints(dict(reference="2CDD", receptor="7D6O", successors="1AAA | 2BBB")),
            {"2CDD", "2BT0", "7D6O", "8J79", "1AAA", "2BBB"},
        )

    def test_transitive_protection_including_other_endpoint(self):
        maps = {k: dict(accessions=[k], c30=[k], c50=[k], pfam=[]) for k in "ABCDEF"}
        maps["B"]["pfam"] = maps["C"]["pfam"] = [17]
        direct = defaultdict(set, {"D": {("pocket", "E")}, "E": {("pocket", "D")}})
        rows = [
            ("a", dict(receptor="A", reference="B")),
            ("c", dict(receptor="C", reference="D")),
            ("e", dict(receptor="E", reference="E")),
            ("f", dict(receptor="F", reference="F")),
        ]
        for order in permutations(rows):
            groups = components(dict(order), lambda r: group_keys(r, maps, direct))
            self.assertEqual(groups, {"a": ["a", "c", "e"], "f": ["f"]})
        self.assertEqual(protein_conflicts(rows[1][1], direct, {"E"}), {"pocket": "E"})

    def test_size_bins_prior_and_additions(self):
        groups = {"a": ["A"], "b": ["B"], "c": ["C", "D", "E"], "x": ["x", "X"]}
        active = {k: dict(added=k == "x", historical=False) for g in groups.values() for k in g}
        roles = assign_groups(groups, active, {"A", "C"}, [("D", "E"), ("X", "x")])
        self.assertEqual(roles, {"a": "train", "b": "test", "c": "test", "x": "train"})
        active["D"]["historical"] = True
        self.assertEqual(assign_groups(groups, active, {"A", "C"}, [("D", "E")])["c"], "train")

    def test_near_analogue_boundary_and_acyclic_ligands(self):
        self.assertTrue(similar(0b1111, 0b10111))
        self.assertFalse(similar(0b1111, 0b10011))
        chem = Chemistry()
        chem.add("x", ligand(15))
        self.assertEqual(chem.conflicts(ligand(23)), {"analogue": "x"})
        self.assertFalse(chem.conflicts(ligand(19)))
        chem.add("s", ligand(1, "core"))
        self.assertEqual(chem.conflicts(ligand(32, "core")), {"scaffold": "s"})
        self.assertEqual(audit.exhaustive({15}, {23, 19})["analogue_hits"], 1)
        self.assertRaises(ValueError, chem.add, "bad", ligand(0))

    def test_independent_scan_detects_similarity_and_pfam(self):
        def fields(code, bits):
            data = {code: dict(accessions=[code], c30=[code], c50=[code], pfam=["one"])}
            return audit.boundaries({code}, [ligand(bits)], [code], data)

        a, b = fields("A", 15), fields("B", 16)
        self.assertRaisesRegex(ValueError, "pfam", audit.compare_sets, "x", a, b, {})
        self.assertEqual(audit.compare_sets("y", a, b, {}, check_pfam=False)["shared"]["pfam"], 1)
        self.assertRaisesRegex(ValueError, "analogue", audit.compare_sets, "x", a, fields("B", 23), {})
        self.assertRaisesRegex(
            ValueError, "pocket", audit.compare_sets, "x", a, b, {"pocket": [("B", "A")]}, check_pfam=False
        )

    def test_sequence_thresholds(self):
        self.assertTrue(related(30, 100, 80, 100, 100, 180))
        self.assertFalse(related(30, 100, 79, 100, 100, 180))
        self.assertTrue(related(45, 100, 100, 100, 300, 340))
        self.assertFalse(related(44, 100, 100, 100, 300, 340))
        self.assertFalse(related(29, 29, 29, 29, 29, 29))

    def test_density_limits(self):
        r = dict(
            rscc=0.8,
            pocket_rscc=0.8,
            rsr=0.35,
            occupancy=0.9,
            max_alt_count=1,
            percent_outliers_chirality=0,
        )
        self.assertEqual(quality(r), "eligible")
        for key_, value in (
            ("occupancy", None),
            ("rscc", 0.79999),
            ("max_alt_count", 2),
            ("percent_outliers_chirality", 0.1),
            ("pocket_rscc", float("nan")),
        ):
            self.assertNotEqual(quality({**r, key_: value}), "eligible")

    def test_interrupted_physical_review(self):
        from .crosscheck import checkpoint

        with TemporaryDirectory() as d:
            folder = Path(d)
            rows = [{"query": "q", "receptor": "p"}]
            checked = [dict(rows[0], failed=[], truth=key("xyz"))]
            self.assertIsNone(checkpoint(folder, key("run"), rows))
            checkpoint(folder, key("run"), rows, checked)
            self.assertEqual(checkpoint(folder, key("run"), rows), checked)
            self.assertIsNone(checkpoint(folder, key("changed"), rows))
            write_rows(next(folder.glob("*.gz")), [{"checksum": "bad"}, *checked])
            self.assertRaises(ValueError, checkpoint, folder, key("run"), rows)

    def test_group_weights(self):
        rows = [
            dict(id=i, task=t, group=g, query_unit=q)
            for i, (t, g, q) in enumerate(
                [("cross", 0, 0), ("cross", 0, 0), ("cross", 0, 1), ("cross", 1, 2), ("redock", 1, 2)]
            )
        ]
        w = weights(rows)
        self.assertEqual(w, {0: 0.0625, 1: 0.0625, 2: 0.125, 3: 0.25, 4: 0.5})
        self.assertEqual(sum(w.values()), 1)

    def test_inner_folds_are_training_only_and_remove_a_receptor_analogue(self):
        from .folds import plan

        # The receptor marker of row 0 matches the query of group 1.
        molecules = {f"q{k}": ligand(1 << (k + 5)) for k in range(5)}
        molecules["ref"] = ligand(1 << 6)
        rows = [
            dict(
                id=str(k) + t,
                task=t,
                role="train",
                group=str(k),
                query_unit=f"q{k}",
                receptor_unit="ref" if k == 0 and t == "cross" else f"q{k}",
            )
            for k in range(5)
            for t in ("cross", "redock")
        ]
        roles = index(plan(rows, molecules), "id")
        field = next(k for k, v in roles["1cross"].items() if v == "check")
        self.assertEqual(roles["0cross"][field], "purge")
        self.assertEqual(roles["0redock"][field], "fit")
        self.assertEqual(roles["1redock"][field], "check")
        self.assertEqual(index(plan(reversed_rows := list(reversed(rows)), molecules), "id"), roles)
        reversed_rows[0]["role"] = "validation"
        self.assertRaises(ValueError, list, plan(reversed_rows, molecules))

    def test_invalid_ids_and_determinism(self):
        with TemporaryDirectory() as d:
            out = [Path(d) / k for k in ("a", "b")]
            for path in out:
                write_rows(path, [{"y": 1, "x": 2}])
            self.assertEqual(out[0].read_bytes(), out[1].read_bytes())
            self.assertEqual(list(records(out[0])), [{"x": 2, "y": 1}])
        self.assertRaises(ValueError, index, [dict(id="x"), dict(id="x")], "id")

    def test_frame_rejects_reflections_and_strips_tags(self):
        data = b"pdb\nsoftware\ncomment\n  1  0 V2000\n    1.0000    2.0000    3.0000 C\nM  END\n$$$$\n"
        t = [[0, 1, 0], [-1, 0, 0], [0, 0, 1], [1, 2, 3]]
        moved = project(data, t)
        self.assertEqual(bounds(moved), [[-1, 3, 6], [20, 20, 20]])
        self.assertRaisesRegex(ValueError, "Reflection", project, data, [t[1], t[0], *t[2:]])
        self.assertRaises(ValueError, project, data, [*t[:3], [0.0, 0.0, float("nan")]])
        tagged = data.replace(b"$$$$", b">  <ID>\nprivate\n\n$$$$")
        self.assertNotIn(b"private", anonymous_query(tagged))
        self.assertNotIn(b"pdb", anonymous_query(tagged))
        self.assertRaises(ValueError, anonymous_query, data + data)

    def test_split_commands(self):
        here = Path(__file__).resolve().parents[2]
        for action in ("install", "rebuild"):
            command = ["bash", str(here / "headwaters.sh"), action]
            if action == "rebuild":
                command.append("fresh start")
            output = check_output(
                command, env=dict(os.environ, PREVIEW="1", HW_INDEX="upstream"), text=True
            )
            self.assertIn("headwaters", output)
        self.assertIn("crosscheck", output)
        self.assertIn("compare-snapshot", output)
        self.assertIn("headwaters.catalog", output)
        self.assertIn("headwaters.sequences", output)
        cached = check_output(
            command, env=dict(os.environ, PREVIEW="1", HW_INDEX="frozen", HW_RAW="local-pdb"), text=True
        )
        self.assertNotIn("headwaters.catalog", cached)
        self.assertNotIn("headwaters.sequences", cached)
        self.assertIn("sequence-links.jsonl.gz", cached)
        self.assertIn("local-pdb", cached)
        self.assertIn("crosscheck", cached)
        self.assertIn("compare-snapshot", cached)
        for study in ("original", "added"):
            plan = check_output(
                ["bash", str(here / "benchmark.sh"), "pack", study],
                env=dict(os.environ, PREVIEW="1"),
                text=True,
            )
            self.assertEqual("-added " in plan, study == "added")

    def test_staging_uses_only_the_molecular_tools(self):
        from .common import ADDED, COMPANION, ORIGINAL

        here = Path(__file__).resolve().parents[2]
        prefix = "/path to/headwaters"
        env = dict(os.environ, PREVIEW="1", HW_PREFIX=prefix)
        for name, panels in (("added", ADDED), ("all", ORIGINAL + ADDED + COMPANION)):
            plan = check_output(["bash", here / "headwaters.sh", "stage", name], env=env, text=True)
            commands = [shlex.split(line) for line in plan.splitlines()]
            staged = [cmd[3] for cmd in commands if "docking_benchmarks.stage" in cmd]
            self.assertCountEqual(staged, panels)
            self.assertIn(prefix + "/prep/bin/python", {cmd[0] for cmd in commands})
            self.assertIn(prefix + "/score/bin/python", {cmd[0] for cmd in commands})
            self.assertNotIn("docking_benchmarks.run", plan)
            self.assertNotIn("bootstrap", plan)
            self.assertEqual("docking_benchmarks.sources astex" in plan, name == "all")


class PackageTests(unittest.TestCase):
    """A self-contained fixture. No real test input, answer or release ledger is touched."""

    def setUp(self):
        work = TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.root = Path(work.name)
        self.atlas = self.root / "atlas"
        resources = []
        self.ids = {}
        self.blobs = {}
        for i, role in enumerate(ROLES):
            rows = []
            for j, task in enumerate(("cross", "redock")):
                unit = f"{i}-{j}"
                name = "hw_" + key(unit)[:20]
                self.ids[role, j] = name

                def content(field):
                    raw = (unit + field).encode()
                    self.blobs[sha(raw)] = raw
                    return sha(raw)

                rec = {k: content(k) for k in INPUTS}
                resources.append(dict(id=unit, files=rec))
                rows.append(
                    dict(
                        id=name,
                        role=role,
                        task=task,
                        group=key(unit)[:16],
                        query_unit=unit,
                        receptor_unit=unit,
                        source="pdb",
                        input_sha256=key(*rec.values()),
                        truth_sha256=content("truth.sdf"),
                    )
                )
            write_table(self.atlas / f"{role}.csv", rows)
        write_rows(self.atlas / "resources.jsonl.gz", resources)
        write_table(
            self.atlas / "folds.csv",
            [dict(id=self.ids["train", j], fold_1=label) for j, label in enumerate(("fit", "check"))],
        )
        self.predictions = self.root / "predictions"
        self.predictions.mkdir()
        self.receipt = self.root / "seal.json"
        self.proc = self.root / "procedure.txt"
        self.artifact = self.root / "model"
        self.registry = self.root / "registry"
        self.release = self.root / "release"
        self.artifact.write_bytes(b"original")
        self.spec = holdout.declaration(self.atlas, "toy", "1", "train", key("env"), "dock", 17, 1, 300)
        self.proc.write_text(ordered(self.spec))

    def packet(self, role, kind, modify=None, corrupt=False, extra=False):
        info = bundle.manifest(self.atlas, role, kind)
        members = {b for row in info["cases"] for b in row["files"].values()}
        if modify:
            modify(info)
        path = self.root / f"{role}-{kind}.zip"
        with ZipFile(path, "w") as z:
            bundle.add(z, "index.json", ordered(info).encode())
            for tag in members:
                bundle.add(z, f"files/{tag}", b"bad" if corrupt else self.blobs[tag])
            if extra:
                bundle.add(z, "answers.sdf", b"not allowed")
        return path

    def test_inputs_have_no_answers_or_case_metadata(self):
        archive = self.packet("validation", "inputs")
        with PoseData(archive, kind="inputs") as data:
            name = self.ids["validation", 0]
            self.assertEqual(data.verify(), 2)
            self.assertEqual(set(data.rows[name]), {"id", "files"})
            self.assertRaises(KeyError, data.read, name, "truth.sdf")
            self.assertRaises(ValueError, data.extract, name, self.root / "v", labels=True)
            self.assertRaises(ValueError, bundle.validate, data, self.atlas, "test", "inputs")
            dest = data.extract(name, self.root / "v")
            self.assertEqual({p.name for p in dest.iterdir()}, set(INPUTS))
        with PoseData(self.packet("train", "training")) as data:
            name = self.ids["train", 1]
            self.assertTrue(data.read(name, "truth.sdf"))
            self.assertEqual(data.fold(self.atlas / "folds.csv", 1), ([self.ids["train", 0]], [name]))
            self.assertTrue((data.extract(name, self.root / "t", labels=True) / "truth.sdf").exists())
        self.assertRaises(ValueError, bundle.manifest, self.atlas, "test", "training")
        with PoseData(self.packet("test", "key")) as data:
            self.assertRaises(ValueError, data.extract, self.ids["test", 0], self.root / "secret")

    def test_reject_unregistered_metadata_and_payloads(self):
        for mutate in (
            lambda m: m.update(pdb="hidden"),
            lambda m: m["cases"][0].update(pdb="hidden"),
            lambda m: m["cases"][0].update(id="../escape"),
            lambda m: m["cases"].append(deepcopy(m["cases"][0])),
        ):
            self.assertRaises(ValueError, PoseData, self.packet("test", "inputs", mutate))
        self.assertRaises(ValueError, PoseData, self.packet("validation", "inputs", extra=True))
        with PoseData(self.packet("test", "inputs", corrupt=True)) as wrong:
            self.assertRaises(ValueError, wrong.verify)

    def test_worker_has_only_three_files(self):
        packet = self.packet("validation", "inputs")
        command = [
            sys.executable,
            "-S",
            "-c",
            "import pathlib,sys; p=list(map(pathlib.Path,sys.argv[1:])); "
            "assert len(list(p[0].parent.iterdir()))==3; p[-1].write_bytes(p[1].read_bytes())",
        ]
        info = run_one((packet, self.root, command, 20, self.ids["validation", 0]))
        self.assertEqual(info["status"], "ok")
        self.assertEqual(info["sha256"], sha(b"1-0query.sdf"))

    def test_missing_invalid_and_unexpected_predictions(self):
        packet = self.packet("validation", "inputs")
        a = self.predictions / (self.ids["validation", 0] + ".sdf")
        a.write_bytes(b"")
        self.assertEqual(holdout.seal(self.atlas, packet, self.predictions, self.receipt), (1, 2))
        holdout.confirm(self.atlas, packet, self.predictions, self.receipt)
        original = self.receipt.read_bytes()
        receipt = holdout.read(self.receipt)
        self.assertEqual(receipt["evaluator"], holdout.evaluator_id())
        self.receipt.write_text(ordered(dict(receipt, evaluator=key("swapped"))))
        self.assertRaisesRegex(
            ValueError,
            "evaluation protocol",
            holdout.confirm,
            self.atlas,
            packet,
            self.predictions,
            self.receipt,
        )
        self.receipt.write_bytes(original)
        a.write_bytes(b"replaced")
        self.assertRaisesRegex(
            ValueError, "changed", holdout.confirm, self.atlas, packet, self.predictions, self.receipt
        )
        a.unlink()
        a.symlink_to(self.proc)
        self.assertRaises(ValueError, holdout.files, self.predictions, {a.stem})
        a.unlink()
        (self.predictions / "alien.sdf").write_bytes(b"test")
        self.assertRaises(ValueError, holdout.files, self.predictions, {a.stem})

    def test_release_requires_prior_freeze_and_blocks_replacement(self):
        packet = self.packet("test", "inputs")
        self.assertRaises(ValueError, holdout.seal, self.atlas, packet, self.predictions, self.receipt)
        args = self.atlas, packet, self.artifact, self.proc, self.registry, self.release
        holdout.issue(*args)
        self.assertRaises(FileExistsError, holdout.issue, *args[:-1], self.root / "other")
        artifacts = self.release / "release.json", self.artifact, self.proc
        self.proc.write_bytes(b"changed")
        self.assertRaises(
            ValueError, holdout.seal, self.atlas, packet, self.predictions, self.receipt, *artifacts
        )
        self.proc.write_text(ordered(self.spec))
        self.assertRaisesRegex(
            ValueError,
            "requires settings",
            holdout.seal,
            self.atlas,
            packet,
            self.predictions,
            self.receipt,
            *artifacts,
        )
        issuance = holdout.read(artifacts[0])
        (self.root / "settings.json").write_text(ordered(issuance["settings"]))
        log = self.root / "calls.jsonl"
        calls = [
            dict(id=self.ids["test", j], status="timeout", exit=None, seconds=300, sha256=None)
            for j in range(2)
        ]
        log.write_text("".join(ordered(r) + "\n" for r in calls))
        holdout.seal(self.atlas, packet, self.predictions, self.receipt, *artifacts)
        self.assertRaises(ValueError, holdout.confirm, self.atlas, packet, self.predictions, self.receipt)
        for _ in range(2):
            holdout.confirm(self.atlas, packet, self.predictions, self.receipt, self.registry)
        (self.predictions / (self.ids["test", 0] + ".sdf")).write_bytes(b"new")
        receipt2 = self.root / "alternative"
        self.assertRaisesRegex(
            ValueError,
            "does not match",
            holdout.seal,
            self.atlas,
            packet,
            self.predictions,
            receipt2,
            *artifacts,
        )
        calls[0].update(exit=0, status="ok", sha256=sha(b"new"))
        log.write_text("".join(ordered(r) + "\n" for r in calls))
        holdout.seal(self.atlas, packet, self.predictions, receipt2, *artifacts)
        self.assertRaisesRegex(
            ValueError,
            "different submission",
            holdout.confirm,
            self.atlas,
            packet,
            self.predictions,
            receipt2,
            self.registry,
        )

    def test_commitment_to_real_command_and_complete_run(self):
        packet = self.packet("test", "inputs")
        cmd = [
            sys.executable,
            "-S",
            "-c",
            "import sys,pathlib; pathlib.Path(sys.argv[-1]).write_bytes(b'toy run')",
            "--seed",
            "17",
        ]
        self.spec["command"] = shlex.join(cmd)
        self.proc.write_text(ordered(self.spec))
        holdout.issue(self.atlas, packet, self.artifact, self.proc, self.registry, self.release)
        worker = Path(__file__).with_name("worker.py")
        out = self.root / "result"
        check_output([sys.executable, "-S", worker, self.release / "inputs.zip", out, *cmd])
        folder = out / "predictions"
        args = (
            self.atlas,
            packet,
            folder,
            self.receipt,
            self.release / "release.json",
            self.artifact,
            self.proc,
        )
        config = out / "settings.json"
        original = holdout.read(config)
        for field, bad in [
            ("command_sha256", key("substitute")),
            ("workers", 3),
            ("timeout", 1),
            ("packet_sha256", key("input")),
            ("worker_sha256", key("wrapper")),
        ]:
            config.write_text(ordered({**original, field: bad}))
            self.assertRaisesRegex(ValueError, "frozen settings", holdout.seal, *args)
        config.write_text(ordered(original))
        path = out / "calls.jsonl"
        logs = path.read_text().splitlines()
        for label, content in [("Incomplete", logs[:1]), ("duplicate", [logs[0]] * 2)]:
            path.write_text("\n".join(content))
            self.assertRaisesRegex(ValueError, label, holdout.seal, *args)
        path.write_text("\n".join(logs))
        self.assertEqual(holdout.seal(*args), (2, 2))
        path.write_text("\n".join(reversed(logs)))
        self.assertRaisesRegex(
            ValueError,
            "Worker log changed",
            holdout.confirm,
            self.atlas,
            packet,
            folder,
            self.receipt,
            self.registry,
        )
        path.write_text("\n".join(logs))
        holdout.confirm(self.atlas, packet, folder, self.receipt, self.registry)

    def test_undeclared_training_and_substituting_artifacts(self):
        packet = self.packet("test", "inputs")
        args = self.atlas, packet, self.artifact, self.proc, self.registry
        self.proc.write_text(ordered(dict(self.spec, pretrained_weights=True)))
        self.assertRaisesRegex(ValueError, "Unapproved", holdout.issue, *args, self.release)
        self.proc.write_text(ordered(self.spec))
        holdout.issue(*args, self.release)
        self.artifact.write_bytes(b"another candidate")
        self.assertRaises(FileExistsError, holdout.issue, *args, self.root / "reissue")
        self.assertRaises(
            ValueError,
            holdout.seal,
            self.atlas,
            packet,
            self.predictions,
            self.receipt,
            self.release / "release.json",
            self.artifact,
            self.proc,
        )

    def test_fixed_denominator_and_cluster_bootstrap(self):
        roster = {
            str(i): dict(task="cross" if i < 4 else "redock", group=("a" if i < 3 else "b"))
            for i in range(5)
        }
        rows = [
            dict(id=k, status="scored" if k == "3" else "missing", valid_2A=k == "3", valid_1A=False)
            for k in roster
        ]
        output = judge.summary(rows, roster)
        self.assertEqual(output["cross"]["valid_2A_rate"], 0.25)
        self.assertEqual(output["cross"]["family_macro_2A"], 0.5)
        self.assertEqual(output["cross"]["family_macro_95"], [0.0, 1.0])
        self.assertIsNone(output["redock"]["group_bootstrap_95"])
        self.assertRaises(ValueError, judge.summary, rows[1:], roster)
        self.assertRaises(ValueError, judge.summary, rows + [rows[0]], roster)

    def test_clean_handoff(self):
        from .handoff import PACKAGES, organize, verify_kit

        export = self.root / "staging"
        for path, role, kind in PACKAGES.values():
            d = export / role / "packages"
            d.mkdir(parents=True, exist_ok=True)
            self.packet(role, kind).rename(d / (kind + ".zip"))
        output = self.root / "handoff"
        organize(self.atlas, export, output)
        kit = output / "development"
        self.assertTrue((output / "release" / "test-key.zip").is_file())
        self.assertTrue((output / "judge" / "validation-key.zip").is_file())
        self.assertNotIn("test", (kit / "allowlist.json").read_text())
        index = kit / "allowlist.json"
        current = index.read_bytes()
        index.write_text(ordered(dict(holdout.read(index), hidden="unexpected")))
        self.assertRaisesRegex(ValueError, "index fields", verify_kit, self.atlas, kit)
        index.write_bytes(current)
        metadata = holdout.read(index)
        metadata["files"]["reader.py"]["external"] = "unexpected"
        index.write_text(ordered(metadata))
        self.assertRaisesRegex(ValueError, "Worker code", verify_kit, self.atlas, kit)
        index.write_bytes(current)
        (kit / "unapproved.sdf").write_bytes(b"label")
        self.assertRaisesRegex(ValueError, "Unexpected", verify_kit, self.atlas, kit)
        self.assertRaises(ValueError, organize, self.atlas, export, output)

    def test_paired_family_changes(self):
        from .compare import paired

        roster = {
            i: dict(task="redock" if i == 4 else "cross", group="a" if i < 3 else "b") for i in range(5)
        }
        before = {i: int(i < 3) for i in range(5)}
        after = {i: int(i == 3) for i in range(5)}
        effect = paired(roster, before, after)["cross"]
        self.assertEqual((effect["gained"], effect["lost"]), (1, 3))
        self.assertEqual((effect["delta_case_rate"], effect["delta_family_macro"]), (-0.5, 0.0))
        self.assertRaises(ValueError, paired, roster, before, {})

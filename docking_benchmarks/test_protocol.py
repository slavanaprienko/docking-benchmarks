"""Small end-to-end invariants for staging, scoring and common CPU settings."""

from argparse import Namespace
import csv
import json
import multiprocessing as mp
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from docking_benchmarks.case import boxes, command
from docking_benchmarks.compare import compare, read_scores
from docking_benchmarks.leaderboard.model import Leaderboard, read_rows
from docking_benchmarks.cpu.audit import check_command
from docking_benchmarks.cpu.launch import METHODS, engine_command
from docking_benchmarks.evaluate import attempt, evaluate_one
from docking_benchmarks.fingerprints import check_references, pose_fingerprint
from docking_benchmarks.poses import first_pose, posex_query_graph
from docking_benchmarks.protocol import FLAGS, classify
from docking_benchmarks.repair import carbonyl_carbon
from docking_benchmarks.run import digest, schedule, tasks
from docking_benchmarks.stage import stage
from docking_benchmarks.sources import ensure, PANELS as SOURCE_PANELS
from docking_benchmarks.fingerprints import ORIGINAL

try:
    from rdkit import Chem
except ImportError:
    Chem = None


class Protocol(unittest.TestCase):
    def test_compare_requires_exact_roster_and_recomputes_per_pose_flags(self):
        board = Leaderboard()
        rows = [r for r in read_rows(board.root, "results/records/cpu-original.csv")
                if r["engine"] == "ensemble" and r["panel"] == "Tide-2026"]
        self.assertEqual(len(rows), 33)
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "tide.csv"

            def write(records):
                with path.open("w", newline="") as stream:
                    writer = csv.DictWriter(stream, fieldnames=rows[0])
                    writer.writeheader()
                    writer.writerows(records)

            write(rows)
            result, = compare(board, path.parent, ["tide"], ["ensemble"])
            self.assertEqual(result[-2:], ["0", "0"])
            for reason, broken in [
                ("missing", rows[1:]),
                ("duplicate", rows + rows[:1]),
                ("mismatch", [dict(rows[0], batch="smoke"), *rows[1:]]),
                ("mismatch", [dict(rows[0], site="apo"), *rows[1:]]),
                ("Inconsistent", [dict(rows[0], valid_top1=str(1 - int(rows[0]["valid_top1"]))), *rows[1:]]),
            ]:
                write(broken)
                with self.subTest(reason=reason), self.assertRaisesRegex(ValueError, reason):
                    read_scores(board, "tide", path, ["ensemble"])

    def test_provider_pins_and_no_overwrites(self):
        registration = json.loads((ORIGINAL / "sources.json").read_text())
        self.assertEqual(set(registration["source_files"]), {f for group in SOURCE_PANELS.values() for f in group})
        with TemporaryDirectory() as tmp, patch("docking_benchmarks.sources.subprocess.run") as call:
            path = Path(tmp) / "source.zip"
            spec = {"url": "https://example.org/source.zip", "sha256": "0" * 64}
            with self.assertRaisesRegex(ValueError, "Obtain source.zip"):
                ensure(path, dict(spec, manual=True), fetch=True)
            with self.assertRaisesRegex(ValueError, "Missing"):
                ensure(path, spec)
            path.write_bytes(b"original")
            with self.assertRaisesRegex(ValueError, "expected"):
                ensure(path, spec, fetch=True)
            self.assertEqual(path.read_bytes(), b"original")
            spec["sha256"] = digest(path)
            ensure(path, spec, fetch=True)
            call.assert_not_called()
            path.unlink()
            call.side_effect = lambda command, **kw: Path(command[-2]).write_bytes(b"other")
            with self.assertRaisesRegex(ValueError, "expected"):
                ensure(path, spec, fetch=True)
            self.assertFalse(path.exists())
            call.side_effect = lambda command, **kw: Path(command[-2]).write_bytes(b"original")
            ensure(path, spec, fetch=True)
            self.assertEqual(path.read_bytes(), b"original")

    def test_joint_endpoint(self):
        self.assertEqual(len(set(FLAGS)), 20)
        flags = dict.fromkeys(FLAGS, True)
        self.assertEqual(classify(2.0, flags), (True, True))
        for value in (2.000001, -0.1, float("inf"), float("nan"), None):
            self.assertEqual(classify(value, flags), (False, False))
        for name in FLAGS:
            incomplete = flags.copy()
            incomplete.pop(name)
            self.assertEqual(classify(1.0, incomplete), (True, False))
            self.assertEqual(classify(1.0, dict(incomplete, **{name: False})), (True, False))

    def test_inspection_matches_actual_commands(self):
        registry = boxes()
        self.assertEqual(len(registry), 2772)
        for key in ("5SAK_ZRY", "1OF1_1E2I", "w1975", "7WA2_BEN"):
            panel, bounds = registry[key]
            with TemporaryDirectory() as tmp:
                folder = Path(tmp)
                (folder / "box.json").write_text(json.dumps(bounds))
                for method in METHODS:
                    args = command(key, panel, bounds, method)
                    check_command({"command": args, "target": key}, method, folder)

    def test_same_bounds_for_every_method(self):
        with TemporaryDirectory() as tmp:
            source = Path(tmp) / "A"
            source.mkdir()
            center, size = [0.1, -2.5, 3.4], [20.1, 22.4, 20]
            (source / "box.json").write_text(json.dumps([center, size]))
            for method in METHODS:
                args = list(map(str, engine_command(method, Path(tmp), source, source, Path(method), center, size)))
                record = {"target": "A", "command": args}
                check_command(record, method, source)
                args[args.index("--size_y") + 1] = "22.3"
                with self.assertRaisesRegex(ValueError, "box"):
                    check_command(record, method, source)

    def test_staging_does_not_copy_answers_or_extra_files(self):
        with TemporaryDirectory() as tmp:
            base = Path(tmp)
            src = base / "inputs/A"
            src.mkdir(parents=True)
            (base / "roster.csv").write_text("target,status,private\nA,included,xyz\n")
            for name in ("protein.pdb", "query.sdf", "box.json", "site.sdf", "truth.sdf"):
                (src / name).write_text(name)
            inventory = {f"inputs/A/{f.name}": digest(f) for f in src.iterdir() if f.name != "truth.sdf"}
            rows = [{"target": "A", "status": "included", "private": "xyz"}]
            with patch("docking_benchmarks.evaluate.frozen_rows", return_value=rows), \
                 patch("docking_benchmarks.fingerprints.hashes", return_value=inventory):
                dest = base / "worker"
                stage(base, "posex", dest)
                self.assertEqual({p.name for p in (dest / "inputs/A").iterdir()},
                                 {"protein.pdb", "query.sdf", "box.json"})
                self.assertEqual((dest / "roster.csv").read_text(), "target,status\nA,included\n")
                self.assertEqual(json.loads((dest / "panel.json").read_text())["preparation"], "posex")
                (src / "query.sdf").write_text("changed")
                with self.assertRaisesRegex(ValueError, "frozen input"):
                    stage(base, "posex", base / "changed")

    def test_queue_preserves_same_lane_after_interruption(self):
        with TemporaryDirectory() as tmp:
            args = Namespace(output=Path(tmp), methods=METHODS)
            rows = list(enumerate({"target": key} for key in "ABCDE"))
            plans = {"panel": (args, rows, {"id": "one"})}

            def write(key, method, cpu):
                path = args.output / "runs" / key / method / "result.json"
                path.parent.mkdir(parents=True)
                path.write_text(json.dumps({"logical_cpu": cpu, "configuration": "one"}))

            # A finished on CPU 7. B was interrupted on CPU 3.
            for method in METHODS:
                write("A", method, 7)
            write("B", METHODS[0], 3)
            held, pending = schedule(plans, [7, 3])
            self.assertEqual(held[7], [])
            self.assertEqual([t[1] for t in held[3]], [1])
            counter = mp.Value("i", 0)
            first = tasks(held[7], pending, counter)
            second = tasks(held[3], pending, counter)
            self.assertEqual(next(first)[1], 2)
            self.assertEqual(next(second)[1], 1)
            self.assertEqual(next(second)[1], 3)
            self.assertEqual([t[1] for t in first], [4])
            self.assertEqual(list(second), [])
            write("B", METHODS[1], 7)
            with self.assertRaisesRegex(ValueError, "same CPU"):
                schedule(plans, [7, 3])

    def test_external_missing_prediction_is_a_miss(self):
        with TemporaryDirectory() as tmp:
            args = Namespace(predictions=Path(tmp), corrected=True, panel="posex", case=None)
            row = evaluate_one(args, {"target": "A", "status": "included"}, "own", None, None)
            self.assertEqual((row["valid_top1"], row["within_2A"], row["evaluation_error"]), (0, 0, "engine_failure"))
            self.assertIsNone(row["seconds"])

    def test_inconsistent_run_is_an_error(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            dest = root / "runs/A/smina"
            dest.mkdir(parents=True)
            args = Namespace(predictions=None, runs=[root], root=root)
            data = {"target": "A", "engine": "smina", "status": 0, "prediction_sha256": "0" * 64}
            (dest / "result.json").write_text(json.dumps(data))
            (dest / "out.sdf").write_text("changed")
            with self.assertRaisesRegex(ValueError, "Prediction missing or changed"):
                attempt(args, "A", "smina")
            args.runs.append(root)
            with self.assertRaisesRegex(ValueError, "got 2"):
                attempt(args, "A", "smina")

    def test_carbon_repair_requires_a_unique_identified_atom(self):
        line = b"ATOM   3578  C   ARG A 100".ljust(76) + b"DU  \n"
        fixed = line[:76] + b" C" + line[78:]
        self.assertEqual(carbonyl_carbon(line, 3578), fixed)
        for bad in (fixed, line + line, line.replace(b"ARG", b"ALA")):
            with self.assertRaises(ValueError):
                carbonyl_carbon(bad, 3578)


@unittest.skipUnless(Chem, "RDKit required for SDF tests")
class Readers(unittest.TestCase):
    def test_reference_check_accepts_reformatting_but_rejects_coordinate_and_stereo_changes(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            ref = root / "A/truth.sdf"
            ref.parent.mkdir()
            rows = [{"target": "A", "status": "included"}]
            mol = Chem.MolFromSmiles("C[C@H](N)O")
            ref.write_text(Chem.MolToMolBlock(mol) + "$$$$\n")
            signature = pose_fingerprint(ref)
            (root / "astex-reference-poses.json").write_text(json.dumps({"A": signature}))
            orig = digest(ref)
            with patch("docking_benchmarks.fingerprints.ORIGINAL", root), \
                    patch("docking_benchmarks.fingerprints.reference_hashes", return_value={"A": orig}):
                check_references(root, rows)
                ref.write_text("Different title" + ref.read_text())
                self.assertNotEqual(orig, digest(ref))
                check_references(root, rows)
                bad = Chem.SDMolSupplier(str(ref))[0]
                conformer = bad.GetConformer()
                pos = conformer.GetAtomPosition(2)
                conformer.SetAtomPosition(2, (pos.x + 0.01, pos.y, pos.z))
                ref.write_text(Chem.MolToMolBlock(bad) + "$$$$\n")
                with self.assertRaisesRegex(ValueError, "registered pose"):
                    check_references(root, rows)
                opposite = Chem.MolFromSmiles("C[C@@H](N)O")
                ref.write_text(Chem.MolToMolBlock(opposite) + "$$$$\n")
                with self.assertRaisesRegex(ValueError, "registered pose"):
                    check_references(root, rows)

    def test_malformed_first_record_cannot_fall_through(self):
        with TemporaryDirectory() as tmp:
            file = Path(tmp) / "out.sdf"
            valid = Chem.MolToMolBlock(Chem.MolFromSmiles("CCO"))
            file.write_text("Malformed\n\n\nBAD\n$$$$\n" + valid + "$$$$\n")
            with self.assertRaises((ValueError, IndexError, OSError)):
                first_pose(file.parent, file)

    def test_posex_retains_first_coordinates_when_removing_an_imine_hydrogen(self):
        from rdkit.Chem import AllChem
        with TemporaryDirectory() as tmp:
            query = Path(tmp) / "query.sdf"
            prediction = Path(tmp) / "out.sdf"
            settings = Chem.SmilesParserParams()
            settings.removeHs = False
            mol = Chem.AddHs(Chem.MolFromSmiles("[H]/N=C(/N)C", settings))
            self.assertEqual(AllChem.EmbedMolecule(mol, randomSeed=17), 0)
            query.write_text(Chem.MolToMolBlock(Chem.MolFromSmiles("N=C(N)C")) + "$$$$\n")
            prediction.write_text(Chem.MolToMolBlock(mol) + "$$$$\n")
            with self.assertRaisesRegex(ValueError, "graph sizes differ"):
                posex_query_graph(query, prediction, corrected=False)
            mapped = posex_query_graph(query, prediction, corrected=True)
            self.assertEqual(mapped.GetNumAtoms(), 4)
            self.assertEqual(Chem.MolToSmiles(mapped), "CC(=N)N")
            # Round trips through an SDF quantize positions to 4 decimals.
            received = {tuple(round(x, 4) for x in pt) for pt in mapped.GetConformer().GetPositions()}
            expected = {tuple(round(x, 4) for x in mol.GetConformer().GetAtomPosition(a.GetIdx()))
                        for a in mol.GetAtoms() if a.GetAtomicNum() > 1}
            self.assertEqual(received, expected)

    def test_posex_only_removes_stereo_hydrogens(self):
        with TemporaryDirectory() as tmp:
            query = Path(tmp) / "query.sdf"
            prediction = Path(tmp) / "out.sdf"
            mol = Chem.MolFromSmiles("FC=CF")
            query.write_text(Chem.MolToMolBlock(mol))
            def sdf(smiles):
                settings = Chem.SmilesParserParams()
                settings.removeHs = False
                molecule = Chem.MolFromSmiles(smiles, settings)
                prediction.write_text(Chem.MolToMolBlock(molecule) + "$$$$\n")
            sdf("FC=CF")
            self.assertEqual(posex_query_graph(query, prediction, corrected=False).GetNumAtoms(), 4)
            self.assertEqual(posex_query_graph(query, prediction, corrected=True).GetNumAtoms(), 4)
            for bad in ("FC=CF.Cl", "FC=CN", "F[C]([2H])=CF"):
                sdf(bad)
                with self.assertRaises(ValueError):
                    posex_query_graph(query, prediction, corrected=True)


if __name__ == "__main__":
    unittest.main()

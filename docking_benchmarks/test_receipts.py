"""Regression tests for geometry sensitivity and the public execution receipts."""

import copy
import csv
import importlib.util
from pathlib import Path
import tempfile
import unittest

from docking_benchmarks.cpu.audit import inventory_digest, portable_command
from docking_benchmarks.cpu.launch import engine_command
from docking_benchmarks.evaluate import AUDIT_FIELDS, FIELDS, save
from docking_benchmarks.receipts import join_score


class Evidence(unittest.TestCase):
    def test_portable_commands_conceal_local_paths_but_retain_every_setting(self):
        def build(root, key, size=20):
            cmd = engine_command("gnina", root / "bin", root / "source" / key, root / "pdbqt" / key,
                                 root / "target" / key / "gnina", [1, -2, 3], [size] * 3)
            return portable_command(cmd)
        a = build(Path("one"), "A")
        b = build(Path("two"), "A")
        self.assertEqual(inventory_digest(a), inventory_digest(b))
        self.assertNotEqual(a, build(Path("two"), "B"))
        self.assertNotEqual(a, build(Path("one"), "A", size=21))
        self.assertIn("--no_gpu", a)
        self.assertIn("A/query.sdf", a)
        self.assertNotIn("one", " ".join(a))

    def test_cannot_replace_an_attempt_or_its_clock(self):
        record = dict.fromkeys(FIELDS + AUDIT_FIELDS, "")
        record.update(case="A", cpu="cpu", status="125", engine="vina")
        receipt = dict(target="A", cpu_model="cpu", status=125, engine="vina", seconds=None,
                       attempted=False, logical_cpu=4, engine_order=0)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "result.json"
            path.write_text("{}")
            result = join_score(record, receipt, path)
            self.assertFalse(result["command_sha256"])
            self.assertFalse(result["prediction_sha256"])
            for field, value in [("seconds", "1"), ("case", "B"), ("status", "0"),
                                 ("cpu", "different"), ("engine", "gnina")]:
                with self.subTest(field=field), self.assertRaises(ValueError):
                    join_score(dict(record, **{field: value}), receipt, path)

    def test_optional_columns_do_not_change_primary_values(self):
        row = dict.fromkeys(FIELDS, "")
        row.update(case="sample", panel="panel", engine="method", rmsd_angstrom=2.4, valid_top1=0)
        audit = dict(row, aromatic_rmsd_angstrom=1.8, aromatic_valid_top1=1, aromatic_error="")
        with tempfile.TemporaryDirectory() as directory:
            original = Path(directory) / "original.csv"
            checked = Path(directory) / "checked.csv"
            save([row], original)
            save([audit], checked)
            with original.open() as one, checked.open() as two:
                raw, additional = next(csv.DictReader(one)), next(csv.DictReader(two))
                self.assertEqual(raw, {k: additional[k] for k in raw})
                self.assertEqual(set(additional) - set(raw), set(AUDIT_FIELDS))

    @unittest.skipUnless(importlib.util.find_spec("posebusters"), "requires the scoring environment")
    def test_benzene_bond_assignment_and_coordinate_invariance(self):
        from rdkit import Chem
        from rdkit.Chem import rdDepictor
        from posebusters.modules.rmsd import check_rmsd
        from docking_benchmarks.aromatic import aromatic_copy, aromatic_rmsd

        reference = Chem.MolFromSmiles("c1ccccc1")
        rdDepictor.Compute2DCoords(reference)
        Chem.Kekulize(reference, clearAromaticFlags=True)
        alternate = Chem.Mol(reference)
        for i in range(6):
            alternate.GetConformer().SetAtomPosition(i, reference.GetConformer().GetAtomPosition((i + 1) % 6))
        saved = copy.deepcopy(alternate.GetConformer().GetPositions())
        self.assertGreater(check_rmsd(alternate, reference)["results"]["rmsd"], 1.)
        fixed = aromatic_copy(alternate)
        self.assertTrue((saved == fixed.GetConformer().GetPositions()).all())
        self.assertFalse(any(a.GetIsAromatic() for a in alternate.GetAtoms()))
        self.assertAlmostEqual(check_rmsd(fixed, aromatic_copy(reference))["results"]["rmsd"], 0.)
        with tempfile.TemporaryDirectory() as directory:
            prediction, truth = (Path(directory) / name for name in ("pred.sdf", "truth.sdf"))
            Chem.MolToMolFile(reference, str(truth))
            Chem.MolToMolFile(alternate, str(prediction))
            self.assertAlmostEqual(aromatic_rmsd(prediction, truth), 0.)

"""Regression tests for geometry sensitivity and the public execution receipts."""

import copy
import csv
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

from docking_benchmarks.cpu.audit import inventory_digest, portable_command
from docking_benchmarks.cpu.launch import engine_command
from docking_benchmarks.evaluate import AUDIT_FIELDS, FIELDS, save
from docking_benchmarks.receipts import join_score, receptor_content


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

    def test_pdbqt_names_ignore_only_the_case_directory(self):
        name = b"REMARK  Name = root/astex/inputs/AB_CD/protein.pdb\n"
        atom = b"ATOM      1  O   ASN A   1      10.123   0.000   0.000   -0.314 OA\n"
        source = name + atom + name
        alt = source.replace(b"/astex/", b"/astex-sites/")
        reference = receptor_content(source, "AB_CD")
        self.assertEqual(reference, receptor_content(alt, "AB_CD"))
        for other in (alt.replace(b"AB_CD", b"ZZ_ZZ"), alt.replace(b"123", b"124"),
                      alt.replace(b"314", b"315"), alt + b"REMARK extra\n", alt[:-1],
                      alt.replace(b"protein.pdb", b"protein-new.pdb")):
            self.assertNotEqual(reference, receptor_content(other, "AB_CD"))
        self.assertNotEqual(receptor_content(source, "ZZ_ZZ"), receptor_content(alt, "ZZ_ZZ"))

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

    def test_public_installer_record_omits_paths_and_binds_the_software(self):
        from .receipts import installation, publish_installation

        files = ("tools/vina", "tools/qvina2", "tools/smina", "tools/obabel", "tools/gnina",
                 "assets/gnina-1.3.3", "assets/vina-1.2.7", "assets/qvina-source.tar.gz", "comparators/bin/smina")
        names = {"vina": "AutoDock Vina v1.2.7", "qvina2": "QuickVina 2.1 (24 Dec, 2017)",
                 "smina": "smina 2020.12.10", "gnina": "gnina v1.3.3", "obabel": "Open Babel 3.1.1",
                 "python": "meeko==0.6.1\npackage @ file:private-data\npillow==13.0.0"}
        data = {"versions": names, "sha256": {"private-data/" + p: "c" * 64 for p in files}, "python": "3.12.16"}
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            bootstrap = root / "bootstrap.json"
            bootstrap.write_text(json.dumps(data))
            software = installation(bootstrap)
            self.assertNotIn("private-data", json.dumps(software))
            self.assertEqual(software["preparation"], {"meeko": "0.6.1", "pillow": "13.0.0"})
            self.assertEqual(software["versions"]["smina"], "2020.12.10")
            for order in ("a", "b", "c"):
                (root / order).mkdir()
            publish_installation(root, root / "a", bootstrap)
            publish_installation(root, root / "b", bootstrap)
            data["python"] = "3.12.17"
            bootstrap.write_text(json.dumps(data))
            with self.assertRaisesRegex(ValueError, "Different installations"):
                publish_installation(root, root / "c", bootstrap)

    def test_failure_categories_do_not_export_log_content(self):
        from .receipts import detail

        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "result.json"
            error = dict(attempted=True, status=1)
            for atom, reason in [("CG0", "pdbqt_ring_type"), ("G2", "pdbqt_ring_type"), ("Yb", "other_atom_type")]:
                (path.parent / "log").write_text(f"private-data '{atom}' is not a valid AutoDock type")
                self.assertEqual(detail(error, {}, path), reason)
            self.assertEqual(detail(dict(error, status=124), {}, path), "timeout")
            self.assertEqual(detail(dict(error, status=126), {}, path), "no_output")
            self.assertEqual(detail(dict(error, attempted=False), {}, path), "conversion")
            self.assertEqual(detail(dict(error, status=0), {"evaluation_error": "evaluation_failure"}, path),
                             "unscored")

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

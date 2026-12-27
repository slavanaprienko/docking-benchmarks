"""Run the real scorer on synthetic files. No study inputs, labels or receipts are needed."""

from importlib import metadata
from pathlib import Path
import shlex
import sys
from tempfile import TemporaryDirectory
import unittest
from zipfile import ZipFile

from . import bundle, holdout, judge
from .common import key, ordered, table, write_rows, write_table
from .compare import compare
from .resources import sha


def installed():
    try:
        return metadata.version("posebusters") == "0.4.4" and metadata.version("rdkit") == "2024.9.1"
    except metadata.PackageNotFoundError:
        return False


@unittest.skipUnless(installed(), "run in the locked scoring environment")
class SyntheticScores(unittest.TestCase):
    def setUp(self):
        from rdkit import Chem
        from rdkit.Chem import AllChem

        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.atlas = self.root / "metadata"

        ligand = Chem.AddHs(Chem.MolFromSmiles("CCO"))
        self.assertEqual(AllChem.EmbedMolecule(ligand, randomSeed=17), 0)
        AllChem.MMFFOptimizeMolecule(ligand)
        ligand = Chem.RemoveHs(ligand)

        def sdf():
            return (Chem.MolToMolBlock(ligand) + "$$$$\n").encode()

        self.positive = sdf()
        for i in range(ligand.GetNumAtoms()):
            c = ligand.GetConformer()
            x, y, z = c.GetAtomPosition(i)
            c.SetAtomPosition(i, (x + 5.0, y, z))
        self.negative = sdf()
        data = {
            "protein.pdb": b"ATOM      1  CA  ALA A   1      14.000  12.000  14.000  1.00  0.00           C  \nEND\n",
            "query.sdf": self.negative,
            "box.json": b"[[0,0,0],[20,20,20]]",
        }
        files = {k: sha(v) for k, v in data.items()}
        self.blobs = {sha(v): v for v in (*data.values(), self.positive)}
        write_rows(self.atlas / "resources.jsonl.gz", [dict(id="x", files=files)])
        self.roster = {}
        for role in ("train", "validation", "test"):
            rows = [
                dict(
                    id="hw_" + key(role, i)[:20],
                    role=role,
                    task=kind,
                    source="fixture",
                    group=str(i),
                    query_unit="x",
                    receptor_unit="x",
                    input_sha256=key(*files.values()),
                    truth_sha256=sha(self.positive),
                )
                for i, kind in enumerate(("cross", "cross", "redock"))
            ]
            self.roster[role] = [r["id"] for r in rows]
            write_table(self.atlas / f"{role}.csv", rows)
        (self.atlas / "folds.csv").write_text("fixture\n")
        self.predictions = self.root / "predictions"
        self.predictions.mkdir()

    def packet(self, role, kind):
        path = self.root / f"{role}-{kind}.zip"
        info = bundle.manifest(self.atlas, role, kind)
        with ZipFile(path, "x") as z:
            bundle.add(z, "index.json", ordered(info).encode())
            for fingerprint in sorted({v for r in info["cases"] for v in r["files"].values()}):
                bundle.add(z, f"files/{fingerprint}", self.blobs[fingerprint])
        return path

    def test_first_only_missing_and_bad_record(self):
        packet, answers = self.packet("validation", "inputs"), self.packet("validation", "key")
        a, b, c = [self.predictions / f"{k}.sdf" for k in self.roster["validation"]]
        a.write_bytes(self.negative + self.positive)
        b.write_bytes(self.positive)

        def trial(name):
            receipt = self.root / (name + ".json")
            holdout.seal(self.atlas, packet, self.predictions, receipt)
            return judge.score(self.atlas, packet, answers, self.predictions, receipt, self.root / name, 1)

        first = trial("first")
        self.assertEqual(first["tasks"]["cross"]["valid_2A"], 1)
        self.assertEqual(first["tasks"]["redock"]["status"], {"missing": 1})
        self.assertAlmostEqual(float(table(self.root / "first" / "validation.csv")[0]["rmsd"]), 5, places=3)
        c.write_bytes(b"malformed\n")
        a.write_bytes(self.positive)
        second = trial("second")
        self.assertEqual(second["tasks"]["redock"]["status"], {"evaluation_error": 1})
        effect = compare(self.atlas, self.root / "first", self.root / "second")
        self.assertEqual(effect["cross"]["delta_case_rate"], 0.5)
        name = self.root / "second" / "result.json"
        name.write_text(ordered(dict(second, evaluator=key("changed evaluator"))))
        self.assertRaisesRegex(
            ValueError, "scoring procedure", compare, self.atlas, self.root / "first", self.root / "second"
        )

    def test_synthetic_release_has_no_per_case_file(self):
        from .worker import run

        packet, answers = self.packet("test", "inputs"), self.packet("test", "key")
        artifact = self.root / "artifact"
        artifact.write_bytes(b"fixture")
        proc = self.root / "proc.json"
        cmd = [
            sys.executable,
            "-S",
            "-c",
            f"import sys,pathlib; pathlib.Path(sys.argv[-1]).write_bytes({self.positive!r})",
        ]
        holdout.exclusive(
            proc,
            holdout.declaration(
                self.atlas, "example", "0", "unfitted", key("env"), shlex.join(cmd), 17, 1, 300
            ),
        )
        reg = self.root / "reg"
        issued = self.root / "issued"
        receipt = self.root / "seal.json"
        holdout.issue(self.atlas, packet, artifact, proc, reg, issued)
        trial = self.root / "run"
        self.assertEqual(run(issued / "inputs.zip", trial, cmd, 1, 300), 3)
        self.predictions = trial / "predictions"
        holdout.seal(
            self.atlas,
            issued / "inputs.zip",
            self.predictions,
            receipt,
            issued / "release.json",
            artifact,
            proc,
        )
        actual = judge.score(
            self.atlas, packet, answers, self.predictions, receipt, self.root / "out", 1, reg
        )
        self.assertEqual(actual["tasks"]["cross"]["valid_2A"], 2)
        self.assertEqual([p.name for p in (self.root / "out").iterdir()], ["result.json"])
        for case in self.roster["test"]:
            self.assertNotIn(case, ordered(actual))

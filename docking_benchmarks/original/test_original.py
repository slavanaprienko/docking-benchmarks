"""Small protocol checks that require no licensed data or docking engine."""

import csv
from hashlib import sha256
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
import zipfile

import numpy as np
from rdkit import Chem

from . import astex, common, posebusters, verify, wierbowski


def molecule_block(smiles, xyz):
    molecule = Chem.MolFromSmiles(smiles)
    conformer = Chem.Conformer(molecule.GetNumAtoms())
    conformer.Set3D(True)
    for index, point in enumerate(xyz):
        conformer.SetAtomPosition(index, point)
    molecule.AddConformer(conformer)
    return Chem.MolToMolBlock(molecule)


class FrozenCohortTests(unittest.TestCase):
    def test_frozen_membership(self):
        rows = common.frozen_rows("astex")
        self.assertEqual(len(rows), 1112)
        self.assertEqual(sum(row["site"] == "1" for row in rows), 877)
        self.assertEqual(len({row["group"] for row in rows}), 65)
        rows = common.frozen_rows("wierbowski")
        self.assertEqual(len(rows), 178)
        self.assertEqual(len({row["group"] for row in rows}), 27)
        self.assertEqual(len(common.frozen_rows("posebusters")), 308)

    def test_atom_serialization_preserves_deposited_type(self):
        atoms = astex.mol2_atoms(b"""@<TRIPOS>ATOM
  1 CA  0.0 1.0 2.0 C.3 472 ARG472
  2 C   1.0 1.0 2.0 Du  472 ARG472
  3 H   0.0 0.0 0.0 H   472 ARG472
  4 O   0.0 0.0 0.0 O.2 473 HOH473
@<TRIPOS>BOND
""")
        pdb = astex.protein_pdb(atoms).decode().splitlines()
        self.assertEqual(len(pdb), 3)
        self.assertEqual(pdb[0][12:16], " CA ")
        self.assertEqual(pdb[0][17:26], "ARG A 472")
        self.assertEqual(pdb[1][76:78], "DU")
        self.assertEqual(pdb[-1], "END")

    def test_local_protein_fit_and_apo_box(self):
        xyz = np.array([[0., 0., 0.], [2., 0., 0.], [0., 2., 0.], [0., 0., 2.], [3., 3., 0.], [3., 0., 3.]])
        shift = np.array([.25, .35, -.15])
        residues = ["ALA", "GLY", "CYS", "ILE", "TYR", "LEU"]

        def atoms(points):
            return [astex.ProteinAtom("CA", "C", res, idx, tuple(point))
                    for idx, (res, point) in enumerate(zip(residues, points, strict=True), 1)]

        origin, target, rotation, matches, error, center = astex.local_alignment(
            atoms(xyz), atoms(xyz + shift), np.array([[0., 0., 0.]]))
        self.assertEqual(matches, 6)
        self.assertLess(error, 1.e-12)
        np.testing.assert_allclose((xyz - origin) @ rotation + target, xyz + shift, atol=1.e-12)
        np.testing.assert_allclose(center, (xyz + shift).mean(0), atol=1.e-12)

    def test_native_mol_repairs_tetravalent_nitrogen(self):
        molecule = Chem.MolFromSmiles("C[N+](C)(C)C")
        nitrogen = next(atom for atom in molecule.GetAtoms() if atom.GetAtomicNum() == 7)
        nitrogen.SetFormalCharge(0)
        block = Chem.MolToMolBlock(molecule).replace("M  END\n", "")
        prepared = astex.native_ligand(block.encode())
        self.assertEqual(Chem.MolToSmiles(prepared), "C[N+](C)(C)C")

    def test_posebusters_copies_reference_and_query_bytes_separately(self):
        key = "7ABC_ABC"
        truth = molecule_block("CO", [(10., 12., 14.), (12., 14., 16.)]).encode()
        query = molecule_block("CO", [(0., 0., 0.), (1.5, 0., 0.)]).encode()
        data = io.BytesIO()
        with zipfile.ZipFile(data, "w") as archive:
            prefix = f"posebusters_benchmark_set/{key}/{key}_"
            for name, value in (("ligand.sdf", truth), ("ligand_start_conf.sdf", query), ("protein.pdb", b"ATOM\n")):
                archive.writestr(prefix + name, value)
        with zipfile.ZipFile(data) as archive:
            files, answer = posebusters.case_files(archive, key)
        self.assertEqual(answer, truth)
        self.assertEqual(files["query.sdf"], query)
        self.assertNotIn("site.sdf", files)
        self.assertEqual(json.loads(files["box.json"]), [[11., 13., 15.], [24, 24, 24]])

    def test_wierbowski_uses_published_subset_and_original_line_number(self):
        original = "carlos_cd/PPARG/PDB_Structures/3PO9_PRO.pdb carlos_cd/PPARG/PDB_Structures/4R2U_LIG_aligned.sdf carlos_cd/PPARG/PDB_Structures/3PO9_LIG_aligned.sdf\n"
        filler = original.replace("PPARG", "AOFB").replace("3PO9", "2C64").replace("4R2U", "2XFN")
        row = dict(group="PPARG", receptor="3PO9", query="4R2U")
        with TemporaryDirectory() as tmp:
            pairs, generalization = Path(tmp) / "pairs.txt", Path(tmp) / "cd_not_training.txt"
            pairs.write_text(filler + original + filler * 7968)
            generalization.write_text("rec lig\ncarlos_cd/PPARG/PDB_Structures/3PO9 4R2U\n")
            result = wierbowski.match_pairs(pairs, generalization, {"w0001": row})
            self.assertEqual(result["w0001"][0], "wierbowski_cd/PPARG/3PO9_PRO.pdb")
            with self.assertRaisesRegex(ValueError, "metadata disagrees"):
                wierbowski.match_pairs(pairs, generalization, {"w0000": row})

    def test_hash_verification_rejects_modified_inference_input(self):
        files = {"protein.pdb": b"protein", "query.sdf": b"query", "box.json": b"box"}
        truth = b"truth"
        row = dict(target="7ABC_ABC", group="7ABC", query="7ABC_ABC", receptor="7ABC", site="0",
                   truth_sha256=sha256(truth).hexdigest(), **{name + "_sha256": sha256(data).hexdigest()
                                                             for name, data in files.items()},
                   **{"site.sdf_sha256": ""})
        with (TemporaryDirectory() as tmp, patch.object(common, "frozen_rows", return_value=[row]),
              patch.object(verify, "frozen_rows", return_value=[row])):
            inputs, answers = Path(tmp) / "inputs", Path(tmp) / "answers"
            inputs.mkdir()
            answers.mkdir()
            writer = common.PreparedPanel("posebusters", inputs, answers, {})
            writer.add(row["target"], files, truth)
            writer.finish()
            self.assertEqual(verify.verify("posebusters", inputs, answers)["input_hash_mismatches"], {})
            self.assertEqual(list(inputs.glob("**/truth.sdf")), [])
            path = inputs / "inputs" / row["target"] / "query.sdf"
            path.write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "SHA-256 mismatch"):
                verify.verify("posebusters", inputs)

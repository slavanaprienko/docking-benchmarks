"""Verify registration, independence and quality gates without source archives."""

import importlib.util
from pathlib import Path
import tempfile
import unittest

from ..case import boxes
from ..fingerprints import DATA
from ..stage import stage
from . import roster
from .selection import protein_groups
from .verify import verify_companions


class CompanionProvenance(unittest.TestCase):
    def test_decisions_and_source_population(self):
        verify_companions(DATA, set(boxes()))
        with self.assertRaisesRegex(ValueError, "overlap"):
            verify_companions(DATA, {roster("redocking")[0]["target"]})

    def test_protein_grouping_transitive_across_accessions_and_sequence(self):
        def entry(accession, seq):
            return {"proteins": [{"uniprot": [accession] if accession else [], "sequence_sha256": seq}]}
        structures = {"a": entry("p", "1"), "b": entry("p", "2"),
                      "c": entry("", "2"), "d": entry("", "3")}
        cases = [{"key": k, "receptor_entry": k} for k in "dcba"]
        self.assertEqual(protein_groups(structures, cases), {"a": "a", "b": "a", "c": "a", "d": "d"})

    def test_prepared_subset_does_not_allow_foreign_panel_or_missing_inputs(self):
        row = roster("redocking")[0]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            key = row["target"]
            (root / "roster.csv").write_text(f"target,status\n{key},included\n")
            with self.assertRaisesRegex(ValueError, "Unknown"):
                stage(root, "astex-reverse", root / "out", case=key)
            with self.assertRaisesRegex(ValueError, "Missing registered"):
                stage(root, "redocking", root / "out", case=key)

    def test_receptor_corrections_are_group_specific(self):
        seen = {}
        for row in roster("astex-reverse"):
            info = (int(row["element_fixes"]), int(row["omitted_terminal_atoms"]), row["protein.pdb_sha256"])
            self.assertEqual(info, seen.setdefault(row["group"], info))
        self.assertEqual(len(seen), 53)
        self.assertEqual(sum(v[0] for v in seen.values()), 149)
        self.assertEqual(sum(v[1] for v in seen.values()), 5)
        self.assertEqual({k: v[1] for k, v in seen.items() if v[1]}, {"2BM2": 4, "2BSM": 1})


@unittest.skipUnless(all(importlib.util.find_spec(x) for x in ("gemmi", "rdkit", "scipy")),
                     "requires the preparation environment")
class Preparation(unittest.TestCase):
    def test_standard_atom_correction_is_narrow(self):
        from ..original.astex import ProteinAtom
        from .reverse import standard_elements

        carbon = ProteinAtom("CB", "DU", "GLU", 2, (0., 0., 0.))
        (typed, _, _), metadata = standard_elements(([carbon], None, None))
        self.assertEqual(typed[0].element, "C")
        self.assertEqual(typed[0].position, carbon.position)
        self.assertEqual(metadata["element_fixes"], 1)
        with self.assertRaisesRegex(ValueError, "Unresolved element"):
            standard_elements(([ProteinAtom("ND1", "DU", "HIS", 1, (0., 0., 0.))], None, None))

    def test_different_charge_is_insufficient_for_a_new_query(self):
        from .reverse import element_graph
        from rdkit import Chem

        self.assertEqual(element_graph(Chem.MolFromSmiles("CCN")), element_graph(Chem.MolFromSmiles("CC[NH3+]")))
        self.assertNotEqual(element_graph(Chem.MolFromSmiles("CCO")), element_graph(Chem.MolFromSmiles("CCN")))

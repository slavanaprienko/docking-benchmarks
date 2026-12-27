"""Small, generated molecules and rigid transformations. No benchmark labels needed."""

import importlib.util
import unittest

REQUIRED = ("gemmi", "Bio", "rdkit", "numpy", "scipy")


@unittest.skipUnless(
    all(importlib.util.find_spec(name) for name in REQUIRED), "needs preparation environment"
)
class ChemistryTests(unittest.TestCase):
    def test_stereo_parent_and_salts(self):
        from rdkit import Chem
        from .chemistry import features

        a, b, c = [
            features(Chem.MolFromSmiles(s))
            for s in ("C[C@@H](F)C(=O)[O-].[Na+]", "C[C@H](F)C(=O)O", "C[C@H](F)c1ccccc1")
        ]
        self.assertEqual(a, b)
        self.assertFalse(a["scaffold"])
        self.assertTrue(c["scaffold"])

    def test_start_and_mapping_are_independent_of_atom_order(self):
        from rdkit import Chem
        import numpy as np
        from .structures import conformer, sdf
        from .targets import map_coordinates

        query = conformer("OC[C@H](F)Cl")
        self.assertEqual(sdf(query), sdf(conformer("OC[C@H](F)Cl")))
        truth = Chem.RemoveHs(query)
        pos = truth.GetConformer().GetPositions()
        self.assertTrue(np.allclose(pos.mean(0), 0))
        reordered = Chem.RenumberAtoms(truth, list(reversed(range(truth.GetNumAtoms()))))
        indices, coords = map_coordinates(sdf(query), sdf(reordered))
        self.assertTrue(np.allclose(pos, coords, atol=1.0e-4))
        self.assertEqual(len(indices), truth.GetNumAtoms())
        self.assertRaises(ValueError, map_coordinates, sdf(query), sdf(conformer("OC[C@@H](F)Cl")))

    def test_fit_to_backbone_and_out_of_box_rejection(self):
        import numpy as np
        from .pairing import transfer
        from .structures import Rejected

        rng = np.random.default_rng(17)
        x = rng.normal(size=(30, 3, 3))
        rot = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
        offset = np.array([7.0, -9.0, 14.0])
        seq = "ACDEFGHIKL" * 3
        mask = np.ones(len(seq), dtype=bool)
        ligand = rng.normal(size=(12, 3))
        q = seq, x, ligand, mask
        r = seq, x @ rot + offset, ligand @ rot + offset + 1.0, mask
        actual, info = transfer(q, r)
        self.assertTrue(np.allclose(actual, ligand @ rot + offset))
        self.assertEqual(info["fit"], 0.0)
        self.assertRaisesRegex(Rejected, "different_site", transfer, q, (seq, r[1], r[2] + 20.0, mask))
        distorted = ligand.copy()
        distorted[0, 0] += 13.0
        self.assertRaisesRegex(Rejected, "outside_box", transfer, (seq, x, distorted, mask), r)
        self.assertRaisesRegex(
            Rejected, "site_coverage", transfer, q, (seq, r[1], r[2], np.arange(len(seq)) < 8)
        )

    def test_local_structural_match(self):
        import numpy as np
        from .pockets import align

        xyz = np.random.default_rng(8).normal(size=(14, 4, 3)) * 4000
        chain = dict(aa=["VAL"] * 14, xyz=xyz.astype(int).tolist(), site=list(range(10)))
        other = {**chain, "xyz": (xyz + 6000).astype(int).tolist()}
        result = align(chain, other, 1, 1, "V" * 14, "V" * 14)
        self.assertEqual(result["identical"], 10)
        self.assertLess(result["rmsd"], 0.003)
        self.assertIsNone(align(chain, other, 1, 1, "V" * 7, "V" * 7))

    def test_diversity_sampling(self):
        from .pairing import choose

        rows = [dict(receptor=i, similarity=0.25 * (i % 4)) for i in range(40)]
        ordered = choose("A", rows)
        self.assertEqual(ordered, choose("A", list(reversed(rows))))
        self.assertEqual(len(ordered), 24)
        self.assertEqual(len({r["similarity"] for r in ordered[:4]}), 4)

    def test_single_residue_alternate(self):
        import gemmi
        from .structures import selected_atoms

        r = gemmi.Residue()
        for name, altloc, occ in [("CA", "\0", 1), ("CB", "A", 0.2), ("CB", "B", 0.8), ("HH", "\0", 1)]:
            a = gemmi.Atom()
            a.name, a.altloc, a.occ, a.element = name, altloc, occ, gemmi.Element(name[0])
            r.add_atom(a)
        selected = selected_atoms(r)
        self.assertEqual([a.name for a in selected], ["CA", "CB"])
        self.assertEqual(selected[-1].altloc, "B")

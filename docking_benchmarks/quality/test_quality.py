"""Input-only diagnostic regressions, independent of any engine's performance."""

from collections import Counter
import importlib.util
import unittest

from .report import tally


class DiagnosticsTest(unittest.TestCase):
    def test_site_uses_size_then_smallest_file_number(self):
        from ..sites import choose

        self.assertEqual(choose({5: 17, 3: 17, 1: 6}), 3)
        self.assertEqual(choose({2: 10, 1: 10}), 1)
        self.assertEqual(choose({1: 2}), 1)

    def test_a_missing_frame_is_not_called_an_outside_site(self):
        counts = Counter()
        row = dict(case="A", references="2", placed="1", connectivity="1", same_distances="0",
                   same_coordinates="0", centroid_gap_angstrom="")
        self.assertTrue(tally(row, counts))
        self.assertEqual((counts["incomplete"], counts["outside"]), (1, 0))
        with self.assertRaisesRegex(ValueError, "placement"):
            tally(dict(row, centroid_gap_angstrom="3.4"), Counter())
        with self.assertRaisesRegex(ValueError, "start check"):
            tally(dict(row, same_coordinates="1"), Counter())

    def test_exterior_threshold_is_strict(self):
        counts = Counter()
        row = dict(case="B", references="1", placed="1", connectivity="1", same_distances="0",
                   same_coordinates="0", centroid_gap_angstrom="2")
        self.assertFalse(tally(row, counts))
        self.assertTrue(tally(dict(row, centroid_gap_angstrom="2.0001"), counts))
        self.assertEqual((counts["outside"], counts["distant"]), (2, 1))


@unittest.skipUnless(importlib.util.find_spec("rdkit"), "Uses the scoring environment")
class MoleculesTest(unittest.TestCase):
    def test_graph_order_shape_and_position_are_distinct(self):
        from rdkit import Chem
        from .__main__ import compare_start, heavy

        def molecule(smiles, points):
            mol = Chem.MolFromSmiles(smiles)
            conf = Chem.Conformer(len(points))
            for idx, point in enumerate(points):
                conf.SetAtomPosition(idx, point)
            mol.AddConformer(conf)
            return heavy(mol)

        xyz = [(0., 0., 0.), (1., 0., 0.), (2., 1., 0.)]
        target = molecule("CCO", xyz)
        # Different bond order remains the same heavy-atom adjacency.
        self.assertEqual(compare_start(target, molecule("O=CC", xyz[::-1])), (True, True, True))
        moved = [(x + 4., y, z) for x, y, z in xyz]
        self.assertEqual(compare_start(target, molecule("CCO", moved)), (True, True, False))
        self.assertEqual(compare_start(target, molecule("COC", xyz)), (False, False, False))

    def test_gap_is_measured_from_nearest_box_point(self):
        from .__main__ import gap

        self.assertAlmostEqual(gap([[4., 5., 0.]], [0., 0., 0.], [2., 2., 2.]), 5.)
        self.assertEqual(gap([[-10., 0., 0.], [10., 0., 0.]], [0., 0., 0.], [4., 4., 4.]), 0.)

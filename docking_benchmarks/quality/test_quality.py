"""Input-only diagnostic regressions, independent of any engine's performance."""

from collections import Counter
import importlib.util
import unittest

from .report import tally


class DiagnosticsTest(unittest.TestCase):
    def test_input_selection_ignores_case_order_and_excludes_retired_first(self):
        from .structures import choose

        items = [dict(panel="example", case=k, obsolete="1XXX" if k in ("A", "D") else "")
                 for k in ("A", "C", "B", "D")]
        hashes = {"A": 1, "B": 1, "C": 1, "D": 2}
        for records in (items, list(reversed(items))):
            result = choose(records, hashes)
            selected = {r["case"]: (r["selection"], r["representative"]) for r in result}
            self.assertEqual(selected, {"A": ("retired", "B"), "C": ("repeat", "B"),
                                        "B": ("keep", "B"), "D": ("retired", "")})
        with self.assertRaisesRegex(ValueError, "crosses panels"):
            choose([dict(items[0], panel="other"), *items[1:]], hashes)

    def test_archive_inventory_and_redocking_groups(self):
        from .structures import summary, verify

        records, groups = verify()
        counts = summary(records, groups)
        self.assertEqual(len(records), 3612)
        self.assertEqual(counts["structures"], 2789)
        self.assertEqual(counts["selected"], {"keep": 3599, "retired": 8, "repeat": 5})
        self.assertEqual(counts["panel_groups"], {"posebusters": 293, "redocking": 318})
        self.assertEqual((counts["joint"], counts["both_panels"]), (573, 38))
        self.assertEqual(len({r["case"] for r in groups}), 660)
        identical = {r["case"]: r for r in records if int(r["identical_inputs"]) > 1}
        self.assertEqual(len(identical), 11)
        self.assertEqual(identical["2BSM_2CDD"]["representative"], "2BSM_2BT0")

    def test_site_uses_size_then_smallest_file_number(self):
        from ..sites import choose

        self.assertEqual(choose({5: 17, 3: 17, 1: 6}), 3)
        self.assertEqual(choose({2: 10, 1: 10}), 1)
        self.assertEqual(choose({1: 2}), 1)

    def test_whole_protein_frames_require_coverage_and_keep_missing_distances(self):
        from .frames import check, enough
        from ..leaderboard.model import ROOT

        self.assertTrue(enough(20, 25, 60))
        self.assertFalse(enough(19, 19, 19))
        self.assertFalse(enough(20, 26, 30))
        counts, unusual = check(ROOT)
        self.assertEqual(sum(counts.values()), 926)
        self.assertEqual(counts[False, "inside"], 22)
        self.assertEqual(counts[False, "outside"], 2)
        self.assertEqual(counts[True, "outside"], 2)
        self.assertEqual(len(unusual), 7)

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
    def test_frame_fit_preserves_handedness_and_refuses_sparse_matches(self):
        import numpy as np
        from .frames import transform

        points = np.random.default_rng(71).normal(size=(35, 3))
        matrix = np.array([[0., 1., 0.], [-1., 0., 0.], [0., 0., 1.]])
        moved = points @ matrix + [2., 5., -3.]
        left, right = (dict(enumerate(x)) for x in (points, moved))
        error, rotation, shift = transform(left, right)
        self.assertLess(error, 1e-9)
        np.testing.assert_allclose(points @ rotation + shift, moved, atol=1e-9)
        reflected, rotation, _ = transform(left, dict(enumerate(-points)))
        self.assertGreater(reflected, 0.01)
        self.assertAlmostEqual(np.linalg.det(rotation), 1.)
        self.assertIsNone(transform(left, dict(enumerate(moved, 10))))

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

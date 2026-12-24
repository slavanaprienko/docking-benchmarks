"""Verify standalone external-engine counts, frozen rosters and report generation."""

from copy import copy
import csv
from dataclasses import replace
import json
from pathlib import Path
import re
import tempfile
import unittest

from .model import FLAGS, Case, Cohort, Leaderboard, Outcome, ROOT, cluster_interval
from .corrections import corrected, REPAIRS
from .integrity import verify, verify_digests
from .report import completed_rate, expansion_parts, generate, invocation_cells, matched_times


class EvidenceTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.board = Leaderboard()

    def test_original_cpu_pool(self):
        pool = self.board.pooled(self.board.registry["pools"][0])
        self.assertEqual([(row.engine, row.valid) for row in pool], [
            ("GNINA default", 793), ("GNINA fast", 735), ("smina", 500), ("AutoDock Vina", 479), ("QuickVina 2", 476),
        ])
        self.assertTrue(all(row.cases == 2094 and row.complete for row in pool))

    def test_complete_expanded_cpu_pool(self):
        spec = self.board.registry["expanded_cpu"]
        original = [family["original"] for family in spec["families"]]
        added = [cohort for family in spec["families"] for cohort in family["added"]]
        expected = {"GNINA default": (254, 1047), "GNINA fast": (226, 961), "smina": (152, 652),
                    "AutoDock Vina": (159, 638), "QuickVina 2": (162, 638)}
        self.assertEqual(set(spec["engines"]), set(expected))
        for engine, (new, total) in expected.items():
            extension = self.board.combined_summary(added, "CPU", engine)
            combined = self.board.combined_summary(original + added, "CPU", engine)
            self.assertEqual((extension.cases, extension.valid, extension.missing), (678, new, 0))
            self.assertEqual((combined.cases, combined.valid, combined.missing), (2772, total, 0))
        ids = ("posex-extension-human", "posex-extension-nonhuman", "wierbowski-extension", "tide-extension")
        self.assertEqual([len(self.board.cohorts[c].cases) for c in ids], [162, 301, 178, 37])

    def test_evidence_and_audit_inventory(self):
        verify(self.board)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "datasets").mkdir()
            (root / "datasets/cases.csv").write_text("case\n")
            (root / "SHA256SUMS").write_text("")
            with self.assertRaisesRegex(ValueError, "without a registered digest"):
                verify_digests(root)
            (root / "SHA256SUMS").write_text("0" * 64 + "  datasets/cases.csv\n")
            with self.assertRaisesRegex(ValueError, "modified benchmark evidence"):
                verify_digests(root)

    def test_failures_only_are_replaced_without_changing_the_roster(self):
        after = corrected(self.board)
        spec, original, added = expansion_parts(after)
        expected = {"GNINA default": 1056, "GNINA fast": 970, "smina": 659,
                    "AutoDock Vina": 640, "QuickVina 2": 640}
        self.assertEqual(set(spec["engines"]), set(expected))
        for engine, count in expected.items():
            combined = after.combined_summary(original + added, "CPU", engine)
            self.assertEqual((combined.cases, combined.valid, combined.missing), (2772, count, 0))
        changed = [(prior, after.outcomes[k][key]) for k, rows in self.board.outcomes.items()
                   for key, prior in rows.items() if prior != after.outcomes[k][key]]
        self.assertEqual(len(changed), 38)
        self.assertTrue(all(old.failure and not old.valid for old, new in changed))
        self.assertEqual(sum(new.valid for old, new in changed), 29)
        with self.assertRaisesRegex(ValueError, "does not match a recorded"):
            corrected(after)

    def test_reject_duplicate_or_incomplete_correction(self):
        board = copy(self.board)
        lines = (board.root / REPAIRS).read_text().splitlines(keepends=True)
        with tempfile.TemporaryDirectory() as tmp:
            board.root = Path(tmp)
            path = board.root / REPAIRS
            path.parent.mkdir(parents=True)
            path.write_text("".join(lines + lines[1:2]))
            with self.assertRaisesRegex(ValueError, "duplicate correction"):
                corrected(board)
            path.write_text("".join(lines[:-1]))
            with self.assertRaisesRegex(ValueError, "Missing corrections"):
                corrected(board)

    def test_matched_time_excludes_unpaired_calls_for_every_engine(self):
        board = corrected(self.board)
        _, original, added = expansion_parts(board)
        self.assertEqual({len(v) for v in matched_times(board, original).values()}, {1631})
        self.assertEqual({len(v) for v in matched_times(board, added).values()}, {673})
        rows = board.outcomes["astex", "CPU", "smina"]
        key = next(iter(rows))
        original_record = rows[key]
        for change in (dict(seconds=None), dict(hardware="different"), dict(timing="different")):
            rows[key] = replace(original_record, **change)
            self.assertEqual({len(v) for v in matched_times(board, original).values()}, {1630})

    def test_gpu_supplementary(self):
        rows = self.board.summaries("posex", "GPU")
        self.assertEqual([(row.engine, row.valid) for row in rows], [
            ("GNINA", 200), ("Uni-Dock", 133), ("Vina-GPU 2.1", 127), ("AutoDock-GPU", 124),
            ("Uni-Dock 2", 123), ("SurfDock", 119),
        ])
        self.assertTrue(all(row.cases == 463 and row.complete for row in rows))

    def test_groups_and_intervals(self):
        counts = {"astex": 65, "posex": 38, "wierbowski": 27, "tide": 33,
                  "posex-extension-human": 7, "posex-extension-nonhuman": 39, "wierbowski-extension": 84, "tide-extension": 18}
        for cohort, count in counts.items():
            self.assertEqual(len({case.group for case in self.board.cohorts[cohort].cases.values()}), count)
        self.assertIsNone(self.board.summary("posebusters", "CPU", "GNINA default").macro)
        self.assertIsNone(self.board.paired_interval("posebusters", "CPU", "GNINA default", "GNINA fast"))
        interval = self.board.paired_interval("posex", "GPU", "GNINA", "Uni-Dock", replicates=1000)
        self.assertAlmostEqual(interval[0], 6700 / 463)
        self.assertEqual(interval, self.board.paired_interval("posex", "GPU", "GNINA", "Uni-Dock", replicates=1000))

    def test_no_partial_pooling(self):
        board = Leaderboard()
        ids = ["posex", "posex-extension-human", "posex-extension-nonhuman"]
        cases = board.outcomes[(ids[1], "CPU", "GNINA default")]
        cases.pop(next(iter(cases)))
        partial = board.combined_summary(ids, "CPU", "GNINA default", common_groups=True)
        self.assertEqual((partial.cases, partial.missing), (926, 1))
        self.assertEqual(completed_rate(partial), "Pending (1 missing)")
        self.assertIsNone(partial.macro)
        self.assertIsNone(board.combined_paired_interval(ids, "CPU", "GNINA default", "GNINA fast"))
        spec = dict(board.registry["expanded_cpu"], engines=["different engine"])
        with self.assertRaisesRegex(ValueError, "published identity"):
            board.validate_expansion(spec)

    def test_duplicate_case_across_original_and_added(self):
        board = Leaderboard()
        old = board.cohorts["wierbowski"].cases
        new = board.cohorts["wierbowski-extension"].cases
        new.pop(next(iter(new)))
        duplicate = next(iter(old))
        new[duplicate] = old[duplicate]
        with self.assertRaisesRegex(ValueError, "Duplicate case"):
            board.validate_expansion(board.registry["expanded_cpu"])

    def test_shared_group_macro(self):
        board = Leaderboard.__new__(Leaderboard)
        old = {key: Case(key, group, "independent") for key, group in [("a", "shared"), ("b", "other")]}
        added = {key: Case(key, "shared", "independent") for key in ("c", "d", "e")}
        board.cohorts = {name: Cohort({"protocol": "p", "metric": "m"}, cases, True)
                         for name, cases in (("old", old), ("added", added))}
        good = Outcome(True, True, None, None, None, None, "synthetic")
        miss = Outcome(False, False, None, None, None, None, "synthetic")
        board.outcomes = {("old", "CPU", "A"): {"a": good, "b": miss}, ("added", "CPU", "A"): dict.fromkeys(added, good),
                          ("old", "CPU", "B"): dict.fromkeys(old, miss), ("added", "CPU", "B"): dict.fromkeys(added, miss)}
        summary = board.combined_summary(["old", "added"], "CPU", "A", common_groups=True)
        self.assertEqual((summary.macro, summary.valid, summary.cases), (.5, 4, 5))
        self.assertEqual(board.combined_paired_interval(["old", "added"], "CPU", "A", "B", replicates=1000), (80, 0, 100))

    def test_scoped_invocation_times(self):
        values, counts = invocation_cells(self.board, ["astex"], "GNINA default")
        self.assertIn("115.41 (AMD EPYC 7702P)", values)
        self.assertIn("112.77 (AMD EPYC 7713)", values)
        self.assertEqual(counts, "371<br>741")
        self.assertEqual(invocation_cells(self.board, ["posex"], "AutoDock Vina"), ["Unavailable", 0])
        values, counts = invocation_cells(self.board, ["posex", "posex-extension-human"], "GNINA default")
        self.assertIn("PoseX-CD Human 463", values)
        self.assertIn("PoseX human extension", values)
        self.assertEqual(sum(map(int, counts.split("<br>"))), 625)

    def test_generated_documents_and_local_links(self):
        documents = generate(self.board)
        base = ROOT / "results"
        for name, content in documents.items():
            self.assertEqual((base / name).read_text(), content, name)
        for source in base.glob("*.md"):
            for match in re.finditer(r"\[[^\]]+\]\(([^)]+)\)", source.read_text()):
                target = match.group(1).split("#", 1)[0]
                if target and "://" not in target:
                    self.assertTrue((base / target).exists(), f"Broken link {source.name}: {target}")



class ReplayTest(unittest.TestCase):
    def test_archive_closes_over_every_attempt(self):
        from docking_benchmarks.replay import compare

        counts, differences = compare(ROOT)
        archived = sum(c["n"] for name, c in counts.items() if " · " not in name)
        sdf = [c for name, c in counts.items() if " · " in name]
        self.assertEqual(archived, 12471)
        self.assertEqual(len(sdf), 9)
        self.assertTrue(all(c["n"] == 463 for c in sdf))
        self.assertEqual(sum(c["failed"] for c in sdf), 54)
        for c in counts.values():
            self.assertEqual(c["replay"] - c["original"], c["gained"] - c["lost"])
        for c in sdf:
            self.assertEqual(c["paired"] + c["unavailable"] + c["missing"], c["n"])
            self.assertEqual(c["aromatic"] - c["standard"], c["aromatic_gained"] - c["aromatic_lost"])
        self.assertEqual(sum(a[1] != b[1] for *_, a, b, _ in differences),
                         sum(c["gained"] + c["lost"] for c in counts.values()))

    def test_misses_cannot_be_rescued_by_missing_checks(self):
        from docking_benchmarks.replay import decision
        from docking_benchmarks.sensitivity import sensitivity

        row = dict.fromkeys(FLAGS, "1")
        row.update(status="0", rmsd_angstrom="2.1", within_2A="0", valid_top1="0",
                   aromatic_rmsd_angstrom="1.7", aromatic_valid_top1="1", aromatic_error="")
        self.assertEqual(decision(row), (False, False, False))
        self.assertEqual(sensitivity(row)["aromatic_gained"], 1)
        row["bond_angles"] = ""
        with self.assertRaisesRegex(ValueError, "alternative"):
            sensitivity(row)
        row["aromatic_valid_top1"] = "0"
        self.assertEqual(sensitivity(row)["aromatic_gained"], 0)
        row.update(status="124", rmsd_angstrom="")
        with self.assertRaisesRegex(ValueError, "missing pose"):
            sensitivity(row)
        row.update(aromatic_rmsd_angstrom="", aromatic_valid_top1="")
        self.assertEqual(sensitivity(row), {"missing": 1})

    def test_unavailable_secondary_never_replaces_a_primary_hit(self):
        from docking_benchmarks.replay import decision
        from docking_benchmarks.sensitivity import sensitivity

        row = dict.fromkeys(FLAGS, "1")
        row.update(status="0", rmsd_angstrom="2", within_2A="1", valid_top1="1",
                   aromatic_rmsd_angstrom="", aromatic_valid_top1="", aromatic_error="unavailable")
        self.assertEqual(decision(row), (True, True, False))
        self.assertEqual(sensitivity(row), {"unavailable": 1})
        row["aromatic_error"] = ""
        with self.assertRaisesRegex(ValueError, "explicit failure"):
            sensitivity(row)
        row.update(status="1")
        with self.assertRaisesRegex(ValueError, "successful evaluation"):
            decision(row)


class FrozenRosterTest(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.root = Path(self.directory.name)
        self.registry = {"version": 1,
            "cohorts": [{"id": "cohort", "title": "Cohort", "protocol": "p", "metric": "m", "geometry_cutoff": "le",
                         "expected_cases": 4, "expected_groups": 2,
                         "roster": {"path": "roster.csv", "case_column": "target", "group_column": "group", "site": "independent"}}],
            "sources": [{"id": "extension", "path": "outcomes.csv", "format": "cpu", "backend": "CPU", "cohort": "cohort",
                         "engine_column": "engine", "hardware_column": "cpu", "timing": "extension-invocation",
                         "expected": {"cohort": ["Alpha", "Beta"]}}],
            "pools": [{"title": "Pool", "backend": "CPU", "cohorts": ["cohort"], "protocol": "p", "metric": "m"}]}
        self.roster = [{"target": str(i), "group": "a" if i < 3 else "b", "status": "included"} for i in range(4)]
        self.rows = [self.row("0"), self.row("1", rmsd=4), self.row("2", status="125", error="preparation_failure", rmsd=None)]
        self.write()

    @staticmethod
    def row(case, engine="Alpha", status="0", error="", rmsd=1.5):
        near = rmsd is not None and rmsd <= 2
        return dict(case=case, engine=engine, status=status, evaluation_error=error, site="independent",
                    rmsd_angstrom="" if rmsd is None else rmsd, within_2A=int(near), valid_top1=int(near), cpu="Test CPU",
                    seconds="" if status == "125" else "2.0", **{flag: "" if rmsd is None else 1 for flag in FLAGS})

    def write(self):
        (self.root / "registry.json").write_text(json.dumps(self.registry))
        for name, rows in (("roster.csv", self.roster), ("outcomes.csv", self.rows)):
            with (self.root / name).open("w", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
                writer.writeheader()
                writer.writerows(rows)

    def load(self):
        return Leaderboard(self.root, Path("registry.json"))

    def test_missing_and_preparation_failure(self):
        board = self.load()
        alpha, beta = board.summaries("cohort", "CPU")
        self.assertEqual((alpha.cases, alpha.valid, alpha.preparation, alpha.missing), (4, 1, 1, 1))
        self.assertEqual((beta.cases, beta.valid, beta.missing), (4, 0, 4))
        self.assertEqual(board.pooled(self.registry["pools"][0]), [])
        self.assertIsNone(board.paired_interval("cohort", "CPU", "Alpha", "Beta"))

    def test_duplicate_outcome(self):
        self.rows.append(self.rows[0])
        self.write()
        with self.assertRaisesRegex(ValueError, "Duplicate outcome"):
            self.load()

    def test_outside_roster(self):
        self.rows.append(self.row("outside"))
        self.write()
        with self.assertRaisesRegex(ValueError, "not in frozen roster"):
            self.load()

    def test_unregistered_engine(self):
        self.rows.append(self.row("3", engine="Gamma"))
        self.write()
        with self.assertRaisesRegex(ValueError, "Unregistered engine"):
            self.load()

    def test_wrong_joint_flag(self):
        self.rows[0]["valid_top1"] = 0
        self.write()
        with self.assertRaisesRegex(ValueError, "Inconsistent geometric/joint"):
            self.load()

    def test_incompatible_pool(self):
        self.registry["pools"][0]["metric"] = "other"
        self.write()
        with self.assertRaisesRegex(ValueError, "Incompatible"):
            self.load()

    def test_frozen_count(self):
        self.roster.pop()
        self.write()
        with self.assertRaisesRegex(ValueError, "Frozen roster changed"):
            self.load()

    def test_complete_failure_counts(self):
        self.rows.append(self.row("3", status="124", error="engine_failure", rmsd=None))
        self.write()
        alpha = self.load().pooled(self.registry["pools"][0])[0]
        self.assertEqual((alpha.valid, alpha.preparation, alpha.docking, alpha.missing), (1, 1, 1, 0))

    def test_bootstrap_equal_groups_and_micro(self):
        counts = {"small": 1, "large": 9}
        delta = {"small": 1, "large": -9}
        self.assertEqual(cluster_interval(counts, delta, replicates=1000)[0], -80)
        self.assertEqual(cluster_interval(counts, delta, replicates=1000, equal_groups=True), (0, -100, 100))


if __name__ == "__main__":
    unittest.main()

"""Test the published CPU trials without loading structures or executing a docking program."""

from contextlib import redirect_stdout
from copy import copy
from dataclasses import replace
from io import StringIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from ..case import LABELS, all_boxes, display, site_boxes
from ..compare import compare, paired_row
from ..cpu.launch import METHODS
from ..quality.report import check as check_quality, site_check
from ..run import SUITE
from ..sites import PANEL as SITES
from .matched import BASE, PANELS, check_launch, check_worker, published
from .model import Leaderboard, ROOT
from .study import runtime


class MatchedStudy(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.archive = Leaderboard()
        cls.original = {k: dict(v) for k, v in cls.archive.outcomes.items()}
        cls.board = published(cls.archive)

    def test_publication_preserves_both_rosters_and_archive(self):
        self.assertEqual(self.archive.outcomes, self.original)
        self.assertEqual(len(self.board.study), 10)
        self.assertEqual(sum(len(v.rows) for v in self.board.study.values()), 18060)
        self.assertEqual(sum(len(v.conversion) for v in self.board.study.values()), 3612)
        self.assertEqual(sum(len(self.board.study[p].rows) for p in SUITE), 13860)
        self.assertEqual(len(self.board.sites.study[SITES].rows), 80)
        self.assertNotIn(SITES, self.board.cohorts)
        self.assertEqual(len(self.board.cohorts["astex"].cases), 1112)
        for cid, cohort in self.board.cohorts.items():
            for engine in LABELS.values():
                results = self.board.outcomes[cid, "CPU", engine]
                self.assertEqual(results.keys(), cohort.cases.keys())
                self.assertTrue(all(row.source.endswith(".csv") and not (row.valid and row.failure)
                                    for row in results.values()))

    def test_scores_match_the_published_columns_on_all_panels(self):
        names = (*PANELS, SITES)
        rows = list(compare(self.board, ROOT / BASE, names, METHODS, expanded=True))
        self.assertEqual(len(rows), (len(names) + 3) * len(METHODS))
        for row in rows:
            self.assertEqual(row[3], row[4], row)
            self.assertEqual(row[-2:], ["0", "0"], row)
        with self.assertRaisesRegex(ValueError, "Provide both"):
            list(compare(self.board, ROOT / BASE, ["astex", "astex-reverse"], METHODS, expanded=True))

    def test_compare_a_single_method_inside_a_full_table(self):
        result, = compare(self.board, ROOT / BASE, ["posex"], ["gnina"], against="vina")
        self.assertEqual(result[:3], ["posex", "GNINA fast", "AutoDock Vina"])
        scores = self.board.outcomes
        new = scores["posex", "CPU", "GNINA fast"]
        old = scores["posex", "CPU", "AutoDock Vina"]
        only = [sum(a[k].valid and not b[k].valid for k in a) for a, b in [(new, old), (old, new)]]
        self.assertEqual(list(map(int, result[-2:])), only)
        with self.assertRaisesRegex(ValueError, "missing"):
            list(compare(self.board, ROOT / BASE, ["posex"], ["unknown"]))

    def test_inspect_an_obsolete_record_keeps_its_actual_attempts(self):
        key = "2BSM_2CDD"
        panel, bounds = all_boxes()[key]
        output = StringIO()
        with redirect_stdout(output):
            display(self.board, panel, key, bounds, METHODS)
        text = output.getvalue()
        for value in ("Receptor 2CDD", "reference 2BSM", "retired", "2BSM_2BT0",
                      "logical CPU", "Shared PDBQT conversion", "results/matched/astex.csv"):
            self.assertIn(value, text)
        rows = sorted((r for r in self.board.study[panel].rows if r["case"] == key),
                      key=lambda r: int(r["engine_order"]))
        for index, row in enumerate(rows):
            self.assertIn(f"{index + 1}. {LABELS[row['engine']]}", text)
        self.assertEqual(text.count("\nbin/"), sum(bool(r["command_sha256"]) for r in rows))

    def test_unique_inputs_and_group_membership_are_separate_from_primary_results(self):
        full = self.board
        self.assertEqual(len(full.keep), 3599)
        self.assertEqual(len(full.redocking_groups), 660)
        self.assertEqual(len(set(full.redocking_groups.values())), 573)
        self.assertFalse(self.archive.cohorts["posebusters"].grouped)
        self.assertEqual(len({c.group for c in full.cohorts["posebusters"].cases.values()}), 293)
        cases = ("tide", "tide-added")
        result = list(compare(full, ROOT / BASE, cases, METHODS, expanded=True, unique=True))
        self.assertEqual(len(result), 15)
        self.assertTrue(all("/67 " in r[3] for r in result[-5:]))
        self.assertTrue(all(r[-2:] == ["0", "0"] for r in result))
        with self.assertRaisesRegex(ValueError, "alternative site"):
            list(compare(full, ROOT / BASE, [SITES], METHODS, unique=True))

    def test_pairing_keeps_changes_together_within_each_group(self):
        first = self.board.outcomes["astex", "CPU", "GNINA default"]
        query = {k: replace(v, valid=False) for k, v in first.items()}
        with patch("docking_benchmarks.compare.cluster_interval", return_value=(0., 0., 0.)) as interval:
            initial = sum(v.valid for v in first.values())
            key = next(iter(first))
            query[key] = replace(first[key], valid=True)
            if initial == 1 and first[key].valid:
                query[key] = replace(first[key], valid=False)
            row = paired_row(self.board, "astex", query, "candidate", "ensemble")
            self.assertEqual(row[2], "GNINA default")
            counts, changes = interval.call_args.args
            self.assertEqual(len(counts), 65)
            self.assertEqual(sum(counts.values()), 1112)
            self.assertEqual(sum(changes.values()), sum(r.valid for r in query.values()) - initial)
            self.assertEqual(sum(changes.values()), int(row[-2]) - int(row[-1]))

    def test_receipt_rejects_different_commands_and_missing_predictions(self):
        study = self.board.study["posex"]
        keys = {k: i for i, k in enumerate(study.conversion)}
        row = next(r for r in study.rows if r["status"] == "0")
        key = row["case"]
        # The registered order comes from the roster, not the sorted conversion table.
        from ..evaluate import frozen_rows
        ordered = [r["target"] for r in frozen_rows("posex", ROOT / "datasets")]
        self.assertEqual(set(ordered), set(keys))
        options = (all_boxes()[key], study.audit["logical_cpus"], ordered.index(key), True)
        check_launch(row, *options)
        for edit in (dict(command_sha256="1" * 64), dict(prediction_sha256=""),
                     dict(logical_cpu="-1"), dict(engine_order="-1"), dict(seconds=""),
                     dict(failure_detail="timeout")):
            with self.subTest(edit=edit), self.assertRaises(ValueError):
                check_launch(dict(row, **edit), *options)
        modified = dict(study.audit, input_inventory_sha256="0" * 64)
        with self.assertRaisesRegex(ValueError, "Different inputs"):
            check_worker("posex", modified, dict.fromkeys(ordered), ROOT / "datasets")

    def test_timing_window_cannot_hide_missing_or_overlapping_jobs(self):
        stamps = json.loads((ROOT / BASE / "wall-clock.json").read_text())
        other = copy(self.board)
        with TemporaryDirectory() as tmp:
            other.root = Path(tmp)
            folder = other.root / BASE
            folder.mkdir(parents=True)
            for update in ({"main": stamps["main"]}, {**stamps, "redocking": stamps["main"]}):
                (folder / "wall-clock.json").write_text(json.dumps(update))
                with self.assertRaises(ValueError):
                    runtime(other)

    def test_site_variant_changes_only_the_registered_boxes(self):
        primary, alt = all_boxes(), site_boxes()
        self.assertEqual(len(primary), 3612)
        self.assertEqual(len(alt), 16)
        self.assertEqual(alt.keys(), self.board.sites.cohorts[SITES].cases.keys())
        for key, (_, bounds) in alt.items():
            self.assertEqual(primary[key][0], "astex")
            self.assertNotEqual(bounds, primary[key][1])
        counts, review = check_quality(ROOT)
        self.assertEqual(counts["astex"]["outside"], 13)
        self.assertEqual(site_check(ROOT)["outside"], 5)
        self.assertEqual(len(review), 38)

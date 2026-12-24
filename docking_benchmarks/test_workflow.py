"""The shell entry point must keep the three phases separate."""

import os
from pathlib import Path
import shlex
import subprocess
import tempfile
import unittest

from .companions import PANELS
from .run import SUITE


class ThreeStages(unittest.TestCase):
    def plan(self, phase, study="all"):
        script = Path(__file__).resolve().parents[1] / "benchmark.sh"
        env = dict(os.environ, PREVIEW="1", PREFIX="tool directory", WORKERS="32")
        with tempfile.TemporaryDirectory() as folder:
            output = subprocess.check_output(["bash", str(script), phase, study], env=env,
                                             cwd=folder, text=True)
            self.assertFalse(list(Path(folder).iterdir()))
        return [shlex.split(line) for line in output.splitlines()]

    def test_each_panel_is_prepared_and_scored_once(self):
        all_panels = set(SUITE).union(PANELS)
        for study, choices in (("main", set(SUITE)), ("companions", set(PANELS)), ("all", all_panels)):
            staged = [cmd[3] for cmd in self.plan("prepare", study)
                      if "docking_benchmarks.stage" in cmd]
            scoring = self.plan("score", study)
            scores = [cmd for cmd in scoring if "docking_benchmarks.evaluate" in cmd]
            audits = [cmd for cmd in scoring if "docking_benchmarks.receipts" in cmd]
            self.assertCountEqual(staged, choices)
            self.assertCountEqual([cmd[cmd.index("--panel") + 1] for cmd in scores], choices)
            self.assertCountEqual([Path(cmd[3]).name for cmd in audits], choices)
            for cmd in scores:
                self.assertIn("--audit-aromaticity", cmd)
                self.assertIn("--corrected", cmd)
                self.assertIn("--answers", cmd)

    def test_stages_registered_wierbowski_selection_before_preparation(self):
        for study in ("main", "all"):
            commands = self.plan("prepare", study)
            mkdir = commands.index(["mkdir", "-p", "build/expanded/wierbowski"])
            copy = commands.index(["cp", "datasets/added/wierbowski/selection.json",
                                   "datasets/added/wierbowski/candidates.csv", "build/expanded/wierbowski/"])
            prep = next(i for i, cmd in enumerate(commands) if "docking_benchmarks.cpu.wierbowski" in cmd)
            self.assertLess(mkdir, copy)
            self.assertLess(copy, prep)

    def test_one_panel_does_not_request_unrelated_sources(self):
        for panel in (*SUITE, *PANELS):
            with self.subTest(panel=panel):
                prepare = self.plan("prepare", panel)
                archives = [cmd for cmd in prepare if "docking_benchmarks.sources" in cmd]
                self.assertEqual(any("astex" in cmd for cmd in archives), panel.startswith("astex"))
                self.assertEqual([cmd[3] for cmd in prepare if "docking_benchmarks.stage" in cmd], [panel])
                dock = [cmd for cmd in self.plan("dock", panel) if "docking_benchmarks.run" in cmd]
                self.assertEqual(len(dock), 1)
                self.assertNotIn("--suite", dock[0])
                self.assertEqual(dock[0][3], f"work/inputs/{panel}")
                scores = [cmd for cmd in self.plan("score", panel) if "docking_benchmarks.evaluate" in cmd]
                self.assertEqual([cmd[cmd.index("--panel") + 1] for cmd in scores], [panel])

    def test_registered_environments_for_conformer_generation(self):
        commands = self.plan("prepare")
        calls = {cmd[2]: cmd[0] for cmd in commands if len(cmd) > 2 and cmd[1] == "-m"}
        self.assertEqual(calls["docking_benchmarks.original.wierbowski"], "tool directory/python/bin/python")
        for name in ("docking_benchmarks.cpu.wierbowski", "docking_benchmarks.tide.serialize"):
            self.assertEqual(calls[name], "tool directory/evaluator/bin/python")

    def test_registered_box_rounding_rejects_actual_changes(self):
        from .stage import registered_box
        import json

        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "box.json"
            expected = [[1.1, 2.2, -3.3], [20, 20, 20]]
            path.write_text(json.dumps([[1.09999999999999, 2.2, -3.3], [20, 20, 20]]))
            self.assertEqual(registered_box(path, expected), json.dumps(expected))
            path.write_text(json.dumps([[1.101, 2.2, -3.3], [20, 20, 20]]))
            with self.assertRaisesRegex(ValueError, "bounds"):
                registered_box(path, expected)

    def test_bond_writer_does_not_admit_other_changes(self):
        from .tide.serialize import same_except_bonds
        left = b"default\nformat\n\nheader\natom1\natom2\n  1  2  1  0\nM  END\n"
        right = left.replace(b"  2  1  0", b"  2  2  0")
        self.assertTrue(same_except_bonds(left, right, 2, 1))
        for edit in (b"  1  2  3  0", b"  1  2  1  6", b"  2  1  1  0"):
            self.assertFalse(same_except_bonds(left, left.replace(b"  1  2  1  0", edit), 2, 1))
        self.assertFalse(same_except_bonds(left, right.replace(b"atom2", b"atom3"), 2, 1))

    def test_worker_archive_only_includes_requested_panels(self):
        for study, expected in (("main", list(SUITE)), ("companions", list(PANELS)),
                                ("all", [*SUITE, *PANELS]), ("astex-sites", ["astex-sites"])):
            self.assertEqual(self.plan("pack", study), [
                ["python3", "-S", "-m", "docking_benchmarks.bundle", *expected,
                 "--output", f"work/worker-{study}.tar.gz"]])

    def test_alternative_marker_has_no_extra_reference(self):
        commands = self.plan("score", "astex-sites")
        score = next(c for c in commands if "docking_benchmarks.evaluate" in c)
        self.assertEqual(score[score.index("--answers") + 1], "work/astex-answers")
        self.assertEqual(score[score.index("--workers") + 1], "16")
        self.assertEqual(len([c for c in self.plan("dock", "astex-sites") if "docking_benchmarks.run" in c]), 1)

    def test_docking_uses_only_staged_files(self):
        commands = self.plan("dock")
        runs = [cmd for cmd in commands if "docking_benchmarks.run" in cmd]
        self.assertEqual(len(runs), 1 + len(PANELS))
        self.assertEqual(sum("--suite" in cmd for cmd in runs), 1)
        for cmd in runs:
            self.assertEqual(cmd[0], "tool directory/python/bin/python")
            self.assertTrue(cmd[3].startswith("work/inputs"))
            self.assertEqual(cmd[cmd.index("--workers") + 1], "32")
        for arg in (arg for cmd in commands for arg in cmd):
            self.assertFalse(any(word in arg for word in ("answers", "truth", "sources/", "site.sdf")))

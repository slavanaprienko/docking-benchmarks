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

"""An input archive includes the allowed files and refuses altered panel metadata."""

from hashlib import sha256
import json
from pathlib import Path
import tarfile
import tempfile
import unittest
from unittest.mock import patch

from .bundle import build, TOOLS
from .fingerprints import ENGINE_FILES


class WorkerArchive(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.base = Path(folder.name)
        self.panel = self.base / "tide"
        self.inputs = self.panel / "inputs/X"
        self.inputs.mkdir(parents=True)
        self.archive = self.base / "cpu.tar.gz"
        self.pins = {}
        for name in ENGINE_FILES:
            (self.inputs / name).write_bytes(name.encode())
            self.pins[f"inputs/X/{name}"] = sha256(name.encode()).hexdigest()
        roster = b"target,status\nX,included\n"
        (self.panel / "roster.csv").write_bytes(roster)
        paths = dict(self.pins)
        paths["roster.csv"] = sha256(roster).hexdigest()
        self.meta = dict(panel="tide", preparation="standard", sha256=paths)
        (self.panel / "panel.json").write_text(json.dumps(self.meta))

    def pack(self):
        with patch("docking_benchmarks.bundle.validate_roster",
                   return_value=[dict(target="X", status="included")]), \
                patch("docking_benchmarks.bundle.hashes", return_value=self.pins.copy()):
            build(self.base, ["tide"], self.archive)

    def test_excludes_other_data_and_local_file_metadata(self):
        for name in ("truth.sdf", "score.json", "site.sdf"):
            (self.inputs / name).write_text("private")
        self.pack()
        with tarfile.open(self.archive) as tar:
            self.assertEqual(set(tar.getnames()), {
                *TOOLS, "WORKER.sha256", "work/inputs/tide/roster.csv", "work/inputs/tide/panel.json",
                *("work/inputs/tide/inputs/X/" + f for f in ENGINE_FILES),
            })
            manifest = tar.extractfile("WORKER.sha256").read().decode().splitlines()
            self.assertEqual(len(manifest) + 1, len(tar.getnames()))
            for line in manifest:
                value, name = line.split("  ")
                entry = tar.getmember(name)
                self.assertTrue(entry.isfile())
                self.assertEqual((entry.mtime, entry.uname, entry.gname), (0, "", ""))
                self.assertEqual(sha256(tar.extractfile(entry).read()).hexdigest(), value)
        first = self.archive.read_bytes()
        with self.assertRaises(FileExistsError):
            self.pack()
        self.archive.unlink()
        self.pack()
        self.assertEqual(first, self.archive.read_bytes())

    def test_disallows_hidden_roster_and_manifest_fields(self):
        settings = self.panel / "panel.json"
        settings.write_text(json.dumps(dict(self.meta, answer="private")))
        with self.assertRaisesRegex(ValueError, "metadata"):
            self.pack()
        self.assertFalse(self.archive.exists())
        settings.write_text(json.dumps(self.meta))
        (self.panel / "roster.csv").write_text("target,status,answer\nX,included,private\n")
        with self.assertRaisesRegex(ValueError, "case order"):
            self.pack()
        self.assertFalse(self.archive.exists())

    def test_rejects_unregistered_file_contents(self):
        (self.inputs / "query.sdf").write_bytes(b"unexpected")
        with self.assertRaisesRegex(ValueError, "Unexpected input"):
            self.pack()
        self.assertFalse(self.archive.exists())

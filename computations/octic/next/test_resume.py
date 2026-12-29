"""Check resumption with one archived batch and tiny dummy processes."""
from pathlib import Path
from shutil import copyfile
from subprocess import CalledProcessError
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch
from zipfile import BadZipFile, ZipFile

import run

FAIL = [sys.executable, "-c", "raise SystemExit(25)"]
EMPTY = [sys.executable, "-c",
         "import sys; print('6 6 7 0\\nCandidates for exact check: 0', file=sys.stderr)"]


class Resume(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name).resolve()

    def directory(self, sanitize, mode="full"):
        args = SimpleNamespace(work=self.base, sanitize=sanitize, mode=mode)
        return run.work_directory(args)

    def test_batches(self):
        ordinary = self.directory(False) / "t0"
        sanitized = self.directory(True) / "t0"
        ordinary.mkdir()
        sanitized.mkdir()
        batch = ordinary / "0_0.zip"
        with ZipFile(run.ROOT / "full.zip") as archive, ZipFile(batch, "w") as out:
            for name in ("t0/0_0.txt", "t0/0_0.log"):
                out.writestr("ordinary/full/" + name, archive.read(name))
            saved = archive.read("t0/0_0.txt")

        # FAIL must be skipped on a hit and observed on a miss.
        key = (0, 0)
        self.assertEqual(run.search(ordinary, FAIL, key), saved)
        with self.assertRaises(CalledProcessError) as error:
            run.search(sanitized, FAIL, key)
        self.assertEqual(error.exception.returncode, 25)
        other = sanitized / batch.name
        self.assertFalse(other.exists())
        wrong_count = [*EMPTY[:2], EMPTY[2].replace("check: 0", "check: 1")]
        with self.assertRaises(AssertionError):
            run.search(sanitized, wrong_count, key)
        self.assertFalse(other.exists())
        run.search(sanitized, EMPTY, key)
        self.assertEqual(run.search(sanitized, FAIL, key), b"")
        self.assertEqual(run.search(ordinary, FAIL, key), saved)
        copyfile(batch, other)
        with self.assertRaises(AssertionError):
            run.search(sanitized, EMPTY, key)
        batch.write_bytes(b"corrupt")
        with self.assertRaises(BadZipFile):
            run.search(ordinary, EMPTY, key)

    def test_sources_and_ranges(self):
        paths = {self.directory(flag, mode) for flag in (False, True)
                 for mode in ("short", "extended", "full")}
        self.assertEqual(len(paths), 6)
        for name in run.FILES:
            copyfile(run.ROOT / name, self.base / name)
        with patch.object(run, "ROOT", self.base):
            self.assertIn(self.directory(False), paths)
            (self.base / "run.py").write_bytes(b"changed")
            for flag in (False, True):
                with self.assertRaisesRegex(ValueError, "Missing or changed"):
                    self.directory(flag)


if __name__ == "__main__":
    unittest.main()

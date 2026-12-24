import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from check_bracket_ks_archive import check, DIRECTORY


class BracketKSArchiveTests(unittest.TestCase):
    def test_archived_rows(self):
        self.assertEqual(check(), (41, 512))

    def test_inconsistent_audit_rejected(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)
            audit = json.loads((DIRECTORY / "audit.json").read_text())
            audit["history_rows"] += 1
            (path / "audit.json").write_text(json.dumps(audit))
            (path / "optimization.tar.gz").symlink_to(DIRECTORY / "optimization.tar.gz")
            with self.assertRaisesRegex(ValueError, "row counts"):
                check(path)

"""Checks for release evidence hashing."""
import sys
import tempfile
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from audit_release_evidence import inventory


class EvidenceTest(unittest.TestCase):
    def test_hashes_and_missing_paths(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root/"data").mkdir()
            (root/"data/result").write_text("one")
            (root/"case").write_text("{}")
            spec = {"runs": [{"report": "case", "cases": [], "artifacts": "data"}]}
            first = inventory(root, spec)
            (root/"data/result").write_text("two")
            self.assertNotEqual(first, inventory(root, spec))
            spec["runs"][0]["artifacts"] = "missing"
            with self.assertRaises(ValueError):
                inventory(root, spec)


if __name__ == "__main__":
    unittest.main()

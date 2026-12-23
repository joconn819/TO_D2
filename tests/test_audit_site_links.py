"""Checks for generated site asset links and anchors."""
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from audit_site_links import audit


class SiteLinkTest(unittest.TestCase):
    def test_missing_asset_and_anchor_are_reported(self):
        with tempfile.TemporaryDirectory() as directory:
            docs = Path(directory)
            (docs / "assets").mkdir()
            (docs / "assets/ok.json").write_text("{}")
            (docs / "plan.html").write_text('<p id="task-1">plan</p>')
            (docs / "results.html").write_text(
                '<a href="assets/ok.json">ok</a>'
                '<a href="assets/missing.log">bad</a>'
                '<a href="#missing">bad anchor</a>'
                '<a href="plan.html#task-1">ok anchor</a>'
                '<p id="dup"></p><p id="dup"></p>')
            failures = audit(docs)
            self.assertEqual(len(failures), 3)
            self.assertTrue(any("missing asset" in f for f in failures))
            self.assertTrue(any("#missing" in f for f in failures))
            self.assertTrue(any("duplicate id" in f for f in failures))


if __name__ == "__main__":
    unittest.main()

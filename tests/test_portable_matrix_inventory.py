"""Pin the portable pairwise screen axes and selected fixtures."""

import json
import sys
import unittest
from itertools import combinations, product
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))

from c3_manifest_coverage import AXES  # noqa: E402
from portable_switch_coverage import coverage, flags, screen_cases  # noqa: E402

ARCHIVE = ROOT / "docs/assets/data/portable-switch-screen-20261216"

# The portable screen axes are intentionally a fixed dictionary: the wider
# production CPU axes (for example regularization_schedule) do not belong to
# this fixture screen. Changing AXES should update this pin deliberately.
PINNED_AXES = {
    "optimizer": ("OC", "MMA"),
    "mapping": ("identity", "one_field_sensitivity", "two_field_density",
                "single_fixed", "single_continued",
                "robust_fixed", "robust_continued"),
    "material": ("SIMP_linear", "SIMP_fixed", "SIMP_continued",
                 "RAMP_linear", "RAMP_fixed", "RAMP_continued"),
    "regularization": ("none", "gradient", "double_well", "phase_field"),
}
# Hard pin for the 42 fixtures selected on 2026-12-16. If an axis edit changes
# the greedy selection without changing the axis sizes, this catches it.
PINNED_SELECTION = (
    {"optimizer": "OC", "mapping": "identity",
     "material": "SIMP_linear", "regularization": "none"},
    {"optimizer": "OC", "mapping": "one_field_sensitivity",
     "material": "SIMP_fixed", "regularization": "gradient"},
    {"optimizer": "OC", "mapping": "two_field_density",
     "material": "SIMP_continued", "regularization": "double_well"},
    {"optimizer": "OC", "mapping": "single_fixed",
     "material": "RAMP_linear", "regularization": "phase_field"},
    {"optimizer": "MMA", "mapping": "identity",
     "material": "SIMP_fixed", "regularization": "double_well"},
)


class PortableSwitchCoverageTests(unittest.TestCase):
    def test_portable_axes_match_the_pinned_matrix(self):
        self.assertEqual(AXES, PINNED_AXES)
        self.assertNotIn("regularization_schedule", AXES)
        self.assertEqual(dict(PINNED_AXES), AXES)

    def test_screen_selects_42_cases_with_the_expected_axes(self):
        rows = screen_cases()
        self.assertEqual(len(rows), 42)
        self.assertEqual(len({tuple(sorted(row.items())) for row in rows}), 42)
        for index, row in enumerate(rows):
            self.assertEqual(tuple(row), tuple(AXES))
            self.assertTrue(all(value in AXES[key] for key, value in row.items()))
        self.assertEqual(rows[:len(PINNED_SELECTION)], list(PINNED_SELECTION))

    def test_screen_covers_every_scientific_pair(self):
        rows = screen_cases()
        axes = tuple(AXES)
        for a, b in combinations(axes, 2):
            expected = set(product(AXES[a], AXES[b]))
            observed = {(row[a], row[b]) for row in rows}
            with self.subTest(axis_a=a, axis_b=b):
                self.assertEqual(observed, expected)

    def test_coverage_reports_missing_pairs_for_incomplete_screens(self):
        rows = screen_cases()
        complete = [{
            "settings": row,
            "return_code": 0,
            "fields": {},
        } for row in rows]
        self.assertEqual(coverage(complete), {
            "completed_screens": 42, "missing_scientific_pairs": []})
        partial = complete[:6]
        result = coverage(partial)
        self.assertEqual(result["completed_screens"], 6)
        self.assertGreater(len(result["missing_scientific_pairs"]), 0)
        failed = [dict(row, return_code=1) for row in complete]
        self.assertEqual(coverage(failed)["missing_scientific_pairs"],
                         coverage([])["missing_scientific_pairs"])

    def test_flags_encode_mapping_material_and_regularization(self):
        cases = {
            "identity": {"optimizer": "OC", "mapping": "identity",
                         "material": "SIMP_linear", "regularization": "none"},
            "one_field": {"optimizer": "OC", "mapping": "one_field_sensitivity",
                          "material": "SIMP_fixed", "regularization": "gradient"},
            "robust": {"optimizer": "MMA", "mapping": "robust_continued",
                       "material": "RAMP_continued", "regularization": "double_well"},
            "single": {"optimizer": "OC", "mapping": "single_fixed",
                       "material": "RAMP_fixed", "regularization": "phase_field"},
        }
        identity = flags(cases["identity"])
        self.assertNotIn("--filter-radius", identity)
        self.assertIn("--material-parameter", identity)
        self.assertEqual(identity[identity.index("--material-parameter") + 1], "1")
        one_field = " ".join(flags(cases["one_field"]))
        self.assertIn("--filter-radius 0.2", one_field)
        self.assertIn("--sensitivity-filter", one_field)
        self.assertIn("--regularization gradient", one_field)
        robust = " ".join(flags(cases["robust"]))
        self.assertIn("--projection-beta 1", robust)
        self.assertIn("--projection-final 8", robust)
        self.assertIn("--robust-offset 0.1", robust)
        self.assertIn("--material ramp", robust)
        self.assertIn("--material-final 5", robust)
        self.assertIn("--regularization double-well", robust)
        single = " ".join(flags(cases["single"]))
        self.assertIn("--projection-beta 4", single)
        self.assertNotIn("--projection-final", single)
        self.assertNotIn("--robust-offset", single)
        self.assertIn("--material-parameter 5", single)
        self.assertNotIn("--material-final", single)
        for row in screen_cases():
            self.assertEqual(flags(row)[:3], ["--jacobi", "--optimizer", row["optimizer"].lower()])

    @unittest.skipUnless((ARCHIVE / "summary.json").is_file(),
                         "archived switch screen is absent")
    def test_archived_switch_screen_matches_current_selection(self):
        summary = json.loads((ARCHIVE / "summary.json").read_text(encoding="utf-8"))
        recorded = json.loads((ARCHIVE / "coverage.json").read_text(encoding="utf-8"))
        self.assertEqual(len(summary), 42)
        self.assertEqual([row["settings"] for row in summary], screen_cases())
        self.assertEqual(coverage(summary), recorded)
        self.assertEqual(recorded, {"completed_screens": 42,
                                    "missing_scientific_pairs": []})
        for row in summary:
            self.assertEqual(row["return_code"], 0)
            self.assertEqual(row["flags"], flags(row["settings"]))


if __name__ == "__main__":
    unittest.main()

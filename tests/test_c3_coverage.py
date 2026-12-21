"""Check manifest gates and generated Stage 2.C.3 probes."""

import json
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from c3_manifest_coverage import accepted, classify, summarize, verified_weight_history
from c3_schedule_pairs import make_case, schedule
from case_config import load_case


class CoverageTests(unittest.TestCase):
    def test_gate_rejects_failed_missing_and_excessive_residuals(self):
        manifest = {
            "status": "completed", "case": {"optimization": {"volume_fraction": 0.4}},
            "measurements": {"final_volume_fraction": 0.4,
                             "true_linear_residuals": {"state": {"maximum": 1e-9}}},
        }
        self.assertTrue(accepted(manifest))
        manifest["measurements"]["true_linear_residuals"]["state"]["maximum"] = 2e-8
        self.assertFalse(accepted(manifest))
        manifest["measurements"]["true_linear_residuals"] = None
        self.assertFalse(accepted(manifest))
        manifest["status"] = "failed"
        self.assertFalse(accepted(manifest))

    def test_generated_options_validate_and_classify(self):
        values = {"optimizer": "OC", "mapping": "robust_continued",
                  "material": "RAMP_linear", "regularization": "phase_field"}
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "case.json"
            case = make_case("heat", 3, values, 1)
            path.write_text(json.dumps(case))
            resolved = load_case(path)
            manifest_case = {"optimizer": resolved["optimizer"],
                             "linear_solver": resolved["linear_solver"],
                             "operator_representation": resolved["operator_representation"],
                             "settings": resolved}
            result = classify(manifest_case, {
                "current_cli_output": {"density_field": "none"},
                "requested_output_cadence": "optimization_only",
            })
            for key, value in values.items():
                self.assertEqual(result[key], value)

    def test_schedule_coverage_requires_actual_weight_history(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "case.csv"
            opt = dict(regularization_weight=.04, regularization_weight_final=.08,
                       regularization_continuation_iterations=2)
            self.assertFalse(verified_weight_history(path, opt, 2))
            text = "iteration,regularization_weight\n0,0.04\n1,0.06\n2,0.08\n3,0.08\n"
            path.write_text(text)
            self.assertTrue(verified_weight_history(path, opt, 3))
            for invalid in (text.replace("0.06", "0.04"), text.replace("2,", "1,"),
                            text.replace("3,0.08", "3,nan"), text.replace("3,0.08", "")):
                path.write_text(invalid)
                self.assertFalse(verified_weight_history(path, opt, 3))
            path.write_text("iteration,regularization_weight\n0,0.04\n1,0.06\n")
            self.assertFalse(verified_weight_history(path, opt, 1))

    def test_continuation_pair_inventory_and_preflight(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            coverage = summarize(root)
            for grid in coverage.values():
                pairs = grid["missing_scientific_pairs"]
                self.assertEqual(len(pairs), 164)
                self.assertNotIn("regularization=none + regularization_schedule=continued", pairs)
                grid["missing_scientific_pairs"] = [p for p in pairs if p.endswith("=continued")]
            schedule(coverage, root / "schedule", 0)
            plan = json.loads((root / "schedule/schedule.json").read_text())
            for grid in plan.values():
                self.assertFalse(grid["remaining"])
                self.assertEqual(len(grid["selected"]), 7)
                for item in grid["selected"]:
                    opt = load_case(root / "schedule" / item["case"])["optimization"]
                    self.assertEqual(opt["regularization_continuation_iterations"], 2)
                    self.assertNotEqual(opt["regularization_type"], "none")

    def test_empty_inventory_schedules_each_grid(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            coverage = summarize(root)
            schedule(coverage, root / "schedule", 1)
            plan = json.loads((root / "schedule/schedule.json").read_text())
            self.assertEqual(len(plan), 4)
            self.assertTrue(all(len(grid["selected"]) == 1 for grid in plan.values()))


if __name__ == "__main__":
    unittest.main()

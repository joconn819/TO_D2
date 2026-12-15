"""Check manifest gates and generated Stage 2.C.3 probes."""

import json
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from c3_manifest_coverage import accepted, classify, summarize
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

import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from case_config import load_case
from case_explanation import explain_model


class ExplanationTests(unittest.TestCase):
    def test_generated_heat(self):
        case = load_case(ROOT / "cases/templates/heat-volume-to-sink-2d.json")
        report = explain_model(case)
        self.assertEqual(report["selected"]["operator"], "matrix_free_portable")
        self.assertEqual(report["selected"]["effective_subdivisions"], [40, 20])
        self.assertIn("normalized", report["conventions"]["load_and_response"])
        self.assertIn("does not convert", report["conventions"]["units"])

    def test_regions_and_elasticity(self):
        case = load_case(ROOT / "cases/heat-domain-regions-2d.json")
        report = explain_model(case)
        self.assertIn("fixed solid", report["conventions"]["volume_fraction"])
        self.assertEqual(len(report["selected"]["domain_regions"]), 2)
        case = load_case(ROOT / "cases/templates/elasticity-cantilever-2d.json")
        self.assertEqual(explain_model(case)["selected"]["kinematics"], "plane_stress")


if __name__ == "__main__":
    unittest.main()

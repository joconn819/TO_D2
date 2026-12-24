import json
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "benchmarks"))
from check_classical_solid_quality import evaluate, heat_solid
from trust_region_heat import HeatProblem


class ClassicalSolidQualityTests(unittest.TestCase):
    def test_full_heat_matches_reference(self):
        mask = np.ones((4, 8), dtype=bool)
        result = heat_solid(mask)
        expected = HeatProblem(8).solve(np.ones(mask.shape))["compliance"]
        self.assertAlmostEqual(result["compliance"], expected, places=11)
        self.assertLess(result["relative_heat_imbalance"], 1e-10)

    def test_disconnected_attachments_rejected(self):
        result = evaluate("elasticity", 8, np.zeros((4, 8)), .5)
        self.assertEqual(result["status"], "rejected")
        self.assertEqual(result["reason"], "disconnected attachments")

    def test_archive_equilibrium(self):
        path = ROOT / "docs/assets/data/classical-solid-quality-20261224/solid-quality.json"
        results = json.loads(path.read_text())
        self.assertEqual(len(results), 12)
        for row in results.values():
            for solid in row["thresholds"].values():
                if solid["status"] == "valid":
                    balance = solid.get("relative_heat_imbalance",
                                        solid.get("relative_vertical_force_imbalance"))
                    self.assertLess(max(solid["relative_free_residual"], balance), 1e-8)


if __name__ == "__main__":
    unittest.main()

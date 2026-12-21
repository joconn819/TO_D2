from pathlib import Path
import csv
import json
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "benchmarks"))
try:
    from check_bridge_frozen_3d import reference
    import numpy as np
except ModuleNotFoundError as error:
    if error.name not in ("numpy", "scipy"):
        raise
    reference = None


@unittest.skipIf(reference is None, "NumPy and SciPy required")
class FrozenBridgeTests(unittest.TestCase):
    def test_frozen_native_field_equilibrium(self):
        case = json.loads((ROOT / "cases/bridge-local-elasticity-3d.json").read_text())
        path = ROOT / ("docs/assets/data/bridge-reference-20261216/native-3d-run/"
                       "bridge-local-elasticity-3d.design.csv")
        with path.open(newline="") as stream:
            design = np.array([float(r["design_value"]) for r in csv.DictReader(stream)])
        coarse, _ = reference(case, design, 1)
        fine, _ = reference(case, design, 2)
        self.assertAlmostEqual(coarse["compliance"], 34.70669845117, places=8)
        self.assertAlmostEqual(fine["compliance"], 38.53959907861, places=8)
        self.assertEqual(fine["applied_force"], -1)
        self.assertLess(fine["moment_imbalance"], 1e-8)


if __name__ == "__main__":
    unittest.main()

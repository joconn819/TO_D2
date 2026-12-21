import importlib.util
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]


@unittest.skipUnless(importlib.util.find_spec("numpy"), "NumPy is required")
class RegularizationSweepTest(unittest.TestCase):
    def test_penalty_and_budget(self):
        sys.path.insert(0, str(ROOT / "benchmarks"))
        from regularization_sweep import run, unit_penalty
        import numpy as np
        rho = np.array([[0., 1.], [0., 1.]])
        self.assertAlmostEqual(unit_penalty(rho, [1., 1.], "gradient", .2), .2)
        self.assertEqual(unit_penalty(rho, [1., 1.], "double_well", .2), 0.)
        with self.assertRaises(ValueError):
            run(None, "serial", 51, None)

    def test_comparison_rejects_mismatches(self):
        sys.path.insert(0, str(ROOT / "benchmarks"))
        from regularization_sweep import compare
        with self.assertRaisesRegex(ValueError, "budgets"):
            compare({"iteration_budget": 1}, {"iteration_budget": 2})

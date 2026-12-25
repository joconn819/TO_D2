import sys
from pathlib import Path
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks"))
from scoped_l_bracket_reference import ScopedBracket


class ScopedBracketTests(unittest.TestCase):
    def test_separate_state_responses(self):
        for depth in (0, 2):
            with self.subTest(depth=depth):
                bracket = ScopedBracket(20, depth)
                x = np.full(bracket.n, .7)
                original = bracket.evaluate(x)[4]
                bracket.force_s *= 2.
                changed = bracket.evaluate(x)[4]
                self.assertAlmostEqual(changed["stress_utilization"],
                                       2*original["stress_utilization"], places=8)
                self.assertAlmostEqual(changed["displacement_utilization"],
                                       original["displacement_utilization"], places=10)
                self.assertLess(changed["state_residual"], 1e-8)

    def test_directional_derivatives(self):
        for depth in (0, 2):
            with self.subTest(depth=depth):
                self.assertLess(ScopedBracket(20, depth).check_derivatives(), 2e-5)


class ScopedBracketRestorationTests(unittest.TestCase):
    def test_bounded_restoration(self):
        result = ScopedBracket(20).optimize(restore=True)
        self.assertLessEqual(result["evaluations"], 100)
        self.assertLessEqual(result["metrics"]["stress_ks_residual"], 0.)
        self.assertLessEqual(result["metrics"]["displacement_ks_residual"], 0.)


if __name__ == "__main__":
    unittest.main()

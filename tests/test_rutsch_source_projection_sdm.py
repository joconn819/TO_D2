import sys
from pathlib import Path
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks"))
from rutsch_source_projection_sdm import design_minimum, SourceProjectionPilot, run


class SourceProjectionTests(unittest.TestCase):
    def test_inverse_floor_and_derivative(self):
        pilot = SourceProjectionPilot(20)
        for beta in (.1, .5, 5.):
            x = np.array([design_minimum(beta), .4, .8])
            rho, derivative = pilot.project(x, beta)
            self.assertAlmostEqual(rho[0], 1e-9, delta=2e-15)
            step = 1e-6
            fd = (pilot.project(x+step, beta)[0]-pilot.project(x-step, beta)[0])/(2*step)
            np.testing.assert_allclose(derivative, fd, rtol=1e-8, atol=1e-9)
        with self.assertRaises(ValueError):
            design_minimum(0.)

    def test_bounded_schedule(self):
        result = run(20, 1)
        self.assertEqual(result["evaluation_count"], 21)
        self.assertEqual(result["history"][0]["beta"], .1)
        self.assertEqual(result["stop_reason"], "screen_budget")


if __name__ == "__main__":
    unittest.main()

"""Independent Q1 heat reference boundary and assembly checks."""
import importlib.util
from pathlib import Path
import sys
import unittest

if importlib.util.find_spec("scipy") is not None:
    import numpy as np
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks"))
    from heat_volume_to_sink_3d_reference import _sink_axis_nodes, solve


@unittest.skipUnless(importlib.util.find_spec("scipy"), "NumPy and SciPy required")
class HeatVolumeToSink3DTest(unittest.TestCase):
    def test_face_selection_and_fallback(self):
        np.testing.assert_array_equal(_sink_axis_nodes(4, [0.25, 0.75]), [1, 2, 3])
        np.testing.assert_array_equal(_sink_axis_nodes(4, [0.01, 0.02]), [0, 1])
        with self.assertRaises(ValueError):
            _sink_axis_nodes(4, [0.7, 0.2])

    def test_uniform_full_sink_analytic_limit(self):
        case = {
            "mesh": {"nx": 8, "ny": 3, "nz": 2, "width": 2,
                     "height": 1, "depth": 1},
            "material": {"thermal_conductivity": 2},
            "load": {"heat_source": 3},
            "optimization": {"penalty": 3, "minimum_conductivity_ratio": 0.01},
        }
        density = np.full((2, 3, 8), 0.4)
        result = solve(case, density)
        conductivity = 2 * (0.01 + 0.99 * 0.4**3)
        # Q1 nodal interpolation gives the exact nodal temperatures, with
        # a compliance quadrature error of q^2 * L * h^2 / (12 k).
        expected = (3**2 * (2**3 / 3 - 2 * (2 / 8)**2 / 12)
                    / conductivity)
        self.assertAlmostEqual(result["thermal_compliance"], expected, places=10)
        self.assertLess(result["relative_heat_imbalance"], 1e-10)
        case["load"]["sink_patch_3d"] = {
            "face": "x_min", "ranges": {"y": [0.3, 0.7], "z": [0.3, 0.7]}}
        patch = solve(case, density)
        self.assertLess(patch["sink_dofs"], result["sink_dofs"])
        self.assertGreater(patch["thermal_compliance"], result["thermal_compliance"])
        self.assertLess(patch["relative_free_residual"], 1e-10)


if __name__ == "__main__":
    unittest.main()

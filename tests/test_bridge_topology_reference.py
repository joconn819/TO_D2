"""Checks for the independent bridge element and optimization pilot."""
import importlib.util
from pathlib import Path
import sys
import unittest

if importlib.util.find_spec("scipy") is not None:
    import numpy as np
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks"))
    from bridge_topology_reference import run, _unit_element_stiffness, _element_stiffness, _CORNERS
    from bridge_solid_reference import solve as solid_bridge
    from bridge_solid_reference import stress_diagnostics


@unittest.skipUnless(importlib.util.find_spec("scipy"), "NumPy and SciPy required")
class BridgeReferenceTest(unittest.TestCase):
    def test_solid_stress_affine_strain(self):
        for corners in (np.array([[0, 0], [1, 0], [1, 1], [0, 1]]), _CORNERS):
            dim = corners.shape[1]
            spacing = np.arange(1, dim+1, dtype=float)
            u = np.zeros_like(corners, dtype=float)
            u[:, 0] = .1*corners[:, 0]*spacing[0]
            values = stress_diagnostics(u.ravel(), np.arange(u.size).reshape(1, -1),
                                        spacing, .3)
            expected = .1/1.3
            for value in values.values():
                self.assertAlmostEqual(value, expected, places=12)

    def test_planar_solid_bridge(self):
        data = dict(dimension=2, counts=[40, 8], lengths=[5, 1],
                    density=[1.0]*320, support_width=.25, deck_thickness=.125,
                    poisson_ratio=.3)
        result = solid_bridge(data, .5)
        self.assertEqual(result["surface_status"], "valid")
        self.assertEqual(result["volume_fraction"], 1)
        self.assertAlmostEqual(result["applied_vertical_force"], -1)
        self.assertLess(result["moment_imbalance"], 1e-8)
        data["density"] = [0.0]*320
        self.assertEqual(solid_bridge(data, .5)["status"], "rejected")

    def test_full_solid_bridge(self):
        data = dict(dimension=3, counts=[20, 2, 4], lengths=[5, 1, 1],
                    density=[1.0]*160, support_width=.25, deck_thickness=.25,
                    poisson_ratio=.3)
        result = solid_bridge(data, .5)
        self.assertEqual(result["surface_status"], "valid")
        self.assertEqual(result["volume_fraction"], 1)
        self.assertAlmostEqual(result["applied_vertical_force"], -1)
        self.assertLess(result["force_imbalance"], 1e-8)

    def test_affine_patch_and_translation(self):
        nu = .3
        lam = nu/((1+nu)*(1-2*nu))
        mu = 1/(2*(1+nu))
        for spacing, corners in (([.4, .2], [[0,0],[1,0],[1,1],[0,1]]),
                                 ([.4, .2, .3], _CORNERS)):
            with self.subTest(dimension=len(spacing)):
                ke = (_unit_element_stiffness(*spacing, nu) if len(spacing) == 2 else
                      _element_stiffness(*spacing, nu))
                coordinates = np.asarray(corners)*spacing
                u = np.zeros_like(coordinates, dtype=float)
                u[:, 0] = coordinates[:, 0]
                self.assertAlmostEqual(float(u.ravel() @ ke @ u.ravel()),
                                       (lam+2*mu)*np.prod(spacing), places=12)
                translation = np.ones(ke.shape[0])
                self.assertLess(np.linalg.norm(ke @ translation), 1e-12)

    def test_pilot_equilibrium_and_gradient(self):
        for dim, counts in ((2, [20, 8]), (3, [20, 4, 4]),
                            (2, [40, 16]), (3, [20, 4, 8])):
            with self.subTest(dimension=dim):
                # The pilot deck thickness must align with the chosen grid.
                result = run(dim, np.array(counts), 2)
                self.assertLess(result["gradient_relative_error"], 1e-5)
                for row in result["history"]:
                    self.assertLess(row["residual"], 1e-8)
                    self.assertLess(row["force_imbalance"], 1e-8)
                    self.assertLessEqual(row["volume"], .3+1e-8)

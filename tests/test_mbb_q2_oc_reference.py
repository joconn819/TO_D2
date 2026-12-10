import unittest

import numpy as np

try:
    from benchmarks.mbb_q2_oc_reference import (
        cone_filter,
        make_mesh,
        oc_update,
        physical_compliance_gradient,
        solve_design,
    )
    from benchmarks.mbb_q2_reference import solve_half_mbb_q2
except ImportError:
    cone_filter = make_mesh = oc_update = None
    physical_compliance_gradient = solve_design = solve_half_mbb_q2 = None


@unittest.skipIf(cone_filter is None,
                 "install benchmark NumPy/SciPy requirements")
class IndependentMbbQ2OcReferenceTests(unittest.TestCase):
    def test_cone_filter_is_row_normalized_and_density_preserving(self):
        w = cone_filter(4, 3, 0.25, 1.0 / 3.0, 0.40)
        np.testing.assert_allclose(w.sum(axis=1), 1.0, rtol=0, atol=2e-15)
        np.testing.assert_allclose(w @ np.full(12, 0.37), 0.37,
                                   rtol=0, atol=2e-15)
        self.assertTrue(np.all(w >= 0.0))

    def test_q2_mesh_dofs_and_compliance_gradient_match_finite_difference(self):
        nx, ny = 3, 2
        mesh = make_mesh(nx, ny, 3.0, 1.0)
        self.assertEqual(mesh[-1], 2 * (2 * nx + 1) * (2 * ny + 1))
        w = cone_filter(nx, ny, 1.0, 0.5, 1.1)
        x = np.linspace(0.38, 0.62, nx * ny)
        rho = w @ x
        value, energy, residual = solve_design(rho, mesh)
        self.assertTrue(np.isfinite(value))
        self.assertLess(residual, 1e-10)
        physical_grad = physical_compliance_gradient(rho, energy)
        design_grad = w.T @ physical_grad
        index, step = 2, 1e-5
        plus, _, _ = solve_design(w @ (x + np.eye(x.size)[index] * step), mesh)
        minus, _, _ = solve_design(w @ (x - np.eye(x.size)[index] * step), mesh)
        finite_difference = (plus - minus) / (2 * step)
        self.assertAlmostEqual(design_grad[index], finite_difference,
                               delta=max(1e-7, abs(finite_difference) * 2e-6))

    def test_assembled_solver_matches_independent_fixed_field_reference(self):
        rho = np.linspace(0.25, 0.75, 6).reshape(2, 3)
        expected = solve_half_mbb_q2(rho)
        actual, _, residual = solve_design(rho, make_mesh(3, 2, 3.0, 1.0))
        self.assertAlmostEqual(actual, expected["compliance"], delta=1e-7)
        self.assertLess(residual, 1e-10)

    def test_oc_update_respects_bounds_move_and_target_volume(self):
        x = np.full(20, 0.5)
        gradient = -np.linspace(0.1, 2.0, 20)
        updated = oc_update(x, gradient, 0.4, move=0.1)
        self.assertTrue(np.all(updated >= 0.0))
        self.assertTrue(np.all(updated <= 1.0))
        self.assertLessEqual(np.max(np.abs(updated - x)), 0.1 + 1e-14)
        self.assertAlmostEqual(float(updated.mean()), 0.4, delta=1e-12)

    def test_oc_density_filter_volume_uses_filter_transpose_weights(self):
        w = cone_filter(5, 3, 0.6, 1.0 / 3.0, 0.8)
        x = np.full(15, 0.5)
        weights = w.T @ np.ones(15)
        updated = oc_update(x, -np.linspace(0.1, 1.0, 15), 0.5,
                            move=0.1, volume_weights=weights)
        self.assertAlmostEqual(float(np.dot(updated, weights)), 7.5,
                               delta=1e-11)
        self.assertLessEqual(float(np.max(np.abs(updated - x))), 0.1 + 1e-14)


if __name__ == "__main__":
    unittest.main()

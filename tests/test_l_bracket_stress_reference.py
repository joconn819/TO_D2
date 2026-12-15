"""Numerical checks for the independent L-bracket stress reference."""
import importlib.util
from pathlib import Path
import sys
import unittest

if importlib.util.find_spec('scipy') is not None:
    import numpy as np
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'benchmarks'))
    from l_bracket_stress_reference import LBracket, von_mises
    from l_bracket_stress_optimization import density_filter


@unittest.skipUnless(importlib.util.find_spec('scipy'), 'NumPy and SciPy required')
class LBracketStressTest(unittest.TestCase):
    def test_von_mises(self):
        for stress, expected in (([3., 0., 0.], 3.),
                                 ([3., 3., 3., 0., 0., 0.], 1e-12),
                                 ([0., 0., 0., 2., 0., 0.], np.sqrt(12.))):
            value, _ = von_mises(np.array(stress))
            self.assertAlmostEqual(float(value), expected, places=11)

    def test_plane_stress_matches_dealii_reference(self):
        model = LBracket(20)
        metrics, _, _ = model.evaluate(np.ones(len(model.dofs)))
        # Existing deal.II case uses E=70 GPa and P=200 kN.
        scaled = metrics['compliance'] * (200000. ** 2 / 70e9)
        self.assertAlmostEqual(scaled, 62.2654672176, places=8)
        self.assertEqual(metrics['active_cells'], 256)
        self.assertEqual(metrics['dofs'], 594)

    def test_total_derivatives_and_balance(self):
        for nz in (0, 2):
            with self.subTest(nz=nz):
                model = LBracket(20, nz)
                index = np.arange(len(model.dofs))
                rho = .4 + .04 * np.sin(index * .73)
                direction = np.cos(index * .37)
                metrics, stress_grad, compliance_grad = model.evaluate(rho)
                step = 1e-6
                plus, _, _ = model.evaluate(rho + step * direction)
                minus, _, _ = model.evaluate(rho - step * direction)
                for key, gradient in (('ks', stress_grad), ('compliance', compliance_grad)):
                    fd = (plus[key] - minus[key]) / (2 * step)
                    np.testing.assert_allclose(gradient @ direction, fd, rtol=2e-5)
                self.assertLess(metrics['free_residual'], 1e-8)
                self.assertLess(metrics['vertical_force_balance'], 1e-8)

    def test_filtered_derivative_and_archived_designs(self):
        data = Path(__file__).resolve().parents[1] / 'docs/assets/data/l-bracket-stress'
        import json
        for name, nz in (('2d', 0), ('3d', 2)):
            with self.subTest(name=name):
                model = LBracket(20, nz)
                centers, mapping = density_filter(model, 20, nz)
                field = np.loadtxt(data / f'density-{name}.csv', delimiter=',', skiprows=1)
                np.testing.assert_allclose(field[:, :model.dim], centers, atol=1e-14)
                rho = mapping @ field[:, model.dim]
                np.testing.assert_allclose(rho, field[:, model.dim+1], atol=1e-14)
                metrics, stress_gradient, compliance_gradient = model.evaluate(rho)
                saved = json.loads((data / f'optimization-{name}.json').read_text())
                for key in ('ks', 'compliance'):
                    self.assertAlmostEqual(metrics[key], saved['final'][key], places=7)
                self.assertTrue(saved['success'])
                self.assertLess(saved['normalized_stress_residual'], 1e-7)
                self.assertLessEqual(float(np.mean(rho)), .4000001)
                direction = np.cos(np.arange(len(rho)) * .37)
                step = 1e-6
                delta = mapping @ direction
                plus, _, _ = model.evaluate(rho + step * delta)
                minus, _, _ = model.evaluate(rho - step * delta)
                for key, gradient in (('ks', stress_gradient), ('compliance', compliance_gradient)):
                    fd = (plus[key] - minus[key]) / (2 * step)
                    np.testing.assert_allclose((mapping.T @ gradient) @ direction, fd, rtol=3e-5)

    def test_native_3d_optimized_density_reference(self):
        import json
        data = Path(__file__).resolve().parents[1] / 'docs/assets/data/l-bracket-native-stress-3d'
        model = LBracket(20, 2)
        centers, mapping = density_filter(model, 20, 2)
        field = np.loadtxt(data / 'pilot.density.csv', delimiter=',', skiprows=1)
        np.testing.assert_allclose(field[:, :3], centers, atol=1e-14)
        rho = mapping @ field[:, 3]
        np.testing.assert_allclose(rho, field[:, 4], atol=1e-14)
        metrics, _, _ = model.evaluate(rho)
        saved = json.loads((data / 'optimization.json').read_text())
        self.assertAlmostEqual(metrics['compliance'], saved['final_compliance'], places=6)
        conservative_ks = metrics['ks'] + np.log(metrics['sample_count']) / 2
        self.assertAlmostEqual(conservative_ks, saved['final_ks_von_mises_stress'], places=7)
        self.assertLessEqual(saved['normalized_stress_residual'], 1e-6)


if __name__ == '__main__':
    unittest.main()

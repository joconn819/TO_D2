import unittest

import numpy as np

from benchmarks.beso_woodbury_reference import woodbury_compliance_change


class WoodburyFiniteVariationTests(unittest.TestCase):
    def test_mixed_add_remove_update_matches_direct_reanalysis(self):
        rng = np.random.default_rng(2047)
        factor = rng.normal(size=(24, 24))
        stiffness = factor.T @ factor + 4.0 * np.eye(24)
        load = rng.normal(size=24)
        basis = rng.normal(size=(24, 5))
        weights = np.array([0.08, 0.04, -0.025, -0.015, 0.01])
        updated_stiffness = stiffness + basis @ np.diag(weights) @ basis.T
        self.assertGreater(np.linalg.eigvalsh(updated_stiffness)[0], 0.0)

        estimate, estimated_state = woodbury_compliance_change(
            stiffness, load, basis, weights
        )
        direct_state = np.linalg.solve(updated_stiffness, load)
        direct_change = load @ direct_state - load @ np.linalg.solve(stiffness, load)

        self.assertAlmostEqual(estimate, direct_change, places=12)
        np.testing.assert_allclose(estimated_state, direct_state, rtol=1e-12, atol=1e-12)

    def test_single_positive_and_negative_updates_match_direct_reanalysis(self):
        stiffness = np.diag([2.0, 3.0, 4.0, 5.0])
        load = np.array([1.0, -2.0, 0.5, 3.0])
        basis = np.eye(4)[:, [1, 3]]
        for weights in (np.array([0.7, 0.2]), np.array([-0.5, -0.8])):
            updated_stiffness = stiffness + basis @ np.diag(weights) @ basis.T
            estimate, _ = woodbury_compliance_change(stiffness, load, basis, weights)
            direct_change = (
                load @ np.linalg.solve(updated_stiffness, load)
                - load @ np.linalg.solve(stiffness, load)
            )
            self.assertAlmostEqual(estimate, direct_change, places=13)


if __name__ == "__main__":
    unittest.main()

#!/usr/bin/env python3
import json
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "benchmarks"))
from check_displacement_solid import evaluate, connected_mask, minimum_connected_volume
from displacement_constraint_reference import solve_q1_cantilever


class DisplacementSolidTest(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((ROOT/"cases/elasticity-displacement-constraint-2d.json").read_text())
        self.density = np.ones((8, 16))

    def test_full_solid_matches_independent_reference(self):
        solid = evaluate(self.case, self.density, .5)
        reference = solve_q1_cantilever(self.case, self.density, load_mode="exact_patch")
        self.assertEqual(solid["status"], "valid")
        self.assertAlmostEqual(solid["compliance"], reference["compliance"], places=9)
        self.assertAlmostEqual(solid["displacement_projection"], reference["displacement_projection"], places=8)
        self.assertEqual(solid["volume_fraction"], 1)

    def test_invalid_threshold_and_shape(self):
        with self.assertRaises(ValueError):
            evaluate(self.case, self.density, 0)
        with self.assertRaises(ValueError):
            evaluate(self.case, self.density.T, .5)

    def test_connected_limit_matches_exhaustive_search(self):
        rng = np.random.default_rng(12)
        for _ in range(12):
            density = rng.integers(1, 9, size=(8, 16))/8
            masks = [(float(t), connected_mask(self.case, density, float(t))[0])
                     for t in np.unique(density)]
            connected = [(t, mask) for t, mask in masks if mask is not None]
            threshold, mask = connected[-1]
            limit = minimum_connected_volume(self.case, density)
            self.assertEqual(limit["last_connected_threshold"], threshold)
            self.assertEqual(limit["minimum_connected_cells"], int(mask.sum()))

    def test_disconnected_attachments(self):
        self.density[:] = 0
        self.assertEqual(evaluate(self.case, self.density, .5)["status"], "rejected")


if __name__ == "__main__":
    unittest.main()

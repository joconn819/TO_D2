#!/usr/bin/env python3
"""Check full-MBB solid-mask reference assembly and attachment guards."""
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks"))
from mbb_full_q1_reference import solve_full_mbb_q1


class FullMBBSolidReferenceTest(unittest.TestCase):
    def test_full_and_cut_masks(self):
        density = np.ones((4, 12))
        mask = np.ones_like(density, dtype=bool)
        full = solve_full_mbb_q1(density)
        masked = solve_full_mbb_q1(density, solid_mask=mask)
        self.assertAlmostEqual(full["compliance"], masked["compliance"], places=10)
        mask[1, 5] = False
        cut = solve_full_mbb_q1(density, solid_mask=mask)
        self.assertGreater(cut["compliance"], full["compliance"])
        self.assertLess(cut["relative_free_residual"], 1e-9)
        mask[-1, 5] = False
        with self.assertRaises(ValueError):
            solve_full_mbb_q1(density, solid_mask=mask)


if __name__ == "__main__":
    unittest.main()

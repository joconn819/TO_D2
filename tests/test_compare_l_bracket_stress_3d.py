import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from compare_l_bracket_stress_3d import compare, overlaps


class ConservativeTransferTests(unittest.TestCase):
    def test_non_nested_overlap(self):
        self.assertEqual(overlaps(0, 2, 3), [(0, 2/3), (1, 1/3)])
        self.assertEqual(overlaps(1, 2, 3), [(1, 1/3), (2, 2/3)])

    def test_constant_field_is_preserved(self):
        coarse = {(0, 0, 0): .6}
        fine = {(i, j, k): .6 for i in range(2) for j in range(2) for k in range(2)}
        result = compare(coarse, fine, (1, 1, 1), (2, 2, 2))
        self.assertAlmostEqual(result["mean_absolute_density_difference"], 0)
        self.assertEqual(result["threshold_0_5_agreement_fraction"], 1)


if __name__ == "__main__":
    unittest.main()

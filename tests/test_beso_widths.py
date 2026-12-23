import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from render_beso_solid_qualification import distance_to_void, member_widths


class WidthTests(unittest.TestCase):
    def test_transform_matches_all_pairs(self):
        mask = [[1, 0, 1, 1], [1, 1, 1, 1], [0, 1, 1, 0]]
        distances = distance_to_void(mask)
        for y, row in enumerate(mask):
            for x in range(len(row)):
                expected = min(math.hypot(x-i, y-j) for j, line in enumerate(mask)
                               for i, value in enumerate(line) if not value)
                self.assertAlmostEqual(distances[y][x], expected)

    def test_free_edge_and_internal_strip(self):
        edge = [[1] * 9] * 3 + [[0] * 9]
        internal = [[0] * 9] + edge
        self.assertEqual(member_widths(edge, 0.5)["p90_physical"], 2.5)
        for field in (edge, internal):
            result = member_widths(field, 0.5, exterior_void=True)
            self.assertEqual(result["p90_physical"], 1.5)
        self.assertEqual(member_widths(internal, 0.5)["p90_physical"], 1.5)

    def test_full_rectangle_and_bad_inputs(self):
        full = [[1] * 9] * 5
        self.assertEqual(member_widths(full, 1, exterior_void=True)["p90_cell_units"], 5)
        for field, spacing in ((full, 1), ([], 1), ([[1], []], 1), (full, 0), (full, math.nan)):
            with self.assertRaises(ValueError):
                member_widths(field, spacing)


if __name__ == "__main__":
    unittest.main()

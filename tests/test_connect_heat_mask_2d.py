"""Check the connectivity and volume repair on a small grid."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from connect_heat_mask_2d import DensityGrid2D, component, connect


class ConnectedHeatMaskTest(unittest.TestCase):
    def test_joins_anchors_and_preserves_volume(self):
        grid = DensityGrid2D(5, 3, (0, 0), (.2, 1/3), (1, 1),
            ((.9, .9, .1, .1, .1), (.1, .6, .6, .6, .1),
             (.9, .9, .1, .1, .1)))
        anchors = {(0, 0), (0, 2)}
        result, audit = connect(grid, anchors, 7)
        mask = {(x, y) for y in range(3) for x in range(5) if result.density[y][x]}
        self.assertEqual(len(mask), 7)
        self.assertTrue(anchors <= mask)
        self.assertEqual(component((0, 0), mask, 5, 3), mask)
        self.assertEqual(audit["retained_cells"], 7)
        with self.assertRaises(ValueError):
            connect(grid, anchors, 1)


if __name__ == "__main__":
    unittest.main()

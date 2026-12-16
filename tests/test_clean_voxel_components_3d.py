"""Check attachment preserving component cleanup."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from clean_voxel_components_3d import BoundaryAttachment3D, DensityGrid3D, clean


class CleanupTest(unittest.TestCase):
    def test_removes_only_unanchored_cells(self):
        values = tuple(tuple(tuple(float((x, y, z) in {(0, 0, 0), (1, 0, 0), (3, 2, 2)})
                                   for x in range(4)) for y in range(3)) for z in range(3))
        grid = DensityGrid3D(4, 3, 3, (0, 0, 0), (0.25, 1/3, 1/3), (1, 1, 1), values)
        sink = BoundaryAttachment3D("sink", "sink", "x_min",
                                    {"y": [0.1, 0.2], "z": [0.1, 0.2]})
        result, audit = clean(grid, 0.5, [sink])
        self.assertEqual(audit["components_before"], 2)
        self.assertEqual(audit["removed_cells"], 1)
        self.assertEqual(result.density[0][0][1], 1)
        self.assertEqual(result.density[2][2][3], 0)
        other = BoundaryAttachment3D("other", "load", "x_max",
                                     {"y": [0.7, 0.9], "z": [0.7, 0.9]})
        with self.assertRaises(ValueError):
            clean(grid, 0.5, [sink, other])


if __name__ == "__main__":
    unittest.main()

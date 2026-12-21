from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks"))
from subcell_fixture import attach, fixture, measures
from density_grid_3d import threshold_mask
from voxel_surface import extract_voxel_surface


class SubcellFixtureTest(unittest.TestCase):
    def test_voxel_reference_and_neck(self):
        grid, data = fixture()
        expected = data["expected"]
        grid, tags = attach(grid, data["attachments"], data["threshold"])
        self.assertEqual(tags.added_cells, expected["attachment_added_cells"])
        mask = threshold_mask(grid, data["threshold"])
        self.assertEqual(sum(sum(row) for plane in mask for row in plane), expected["retained_cells"])
        for plane in mask:
            self.assertEqual(sum(row[8] for row in plane), 1)
            self.assertEqual(plane[4][3], 0)
            self.assertEqual(plane[4][11:13], [1, 1])
        result = measures(extract_voxel_surface(grid, data["threshold"]))
        self.assertAlmostEqual(result["volume"], expected["voxel_volume"])
        for key in ("surface_components", "euler_characteristic"):
            self.assertEqual(result[key], expected[key])


if __name__ == "__main__":
    unittest.main()

from dataclasses import replace
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks"))
from subcell_fixture import fixture, measures
from subcell_surface_comparison import compare
from density_grid_3d import DensityGrid3D
from marching_tetrahedra import extract_subcell_surface


class MarchingTests(unittest.TestCase):
    def setUp(self):
        self.grid = DensityGrid3D(2, 1, 1, (2., -1., 3.), (.5, 2., .25),
                                  (1., 2., .25), (((0., 1.),),))

    def test_plane_and_box_caps(self):
        # Linear from x=2.25 to 2.75, constant to the two end faces.
        for threshold in (.25, .5, .75):
            result = extract_subcell_surface(self.grid, threshold)
            cut = 2.25 + .5 * threshold
            self.assertAlmostEqual(min(p[0] for p in result.vertices), cut)
            self.assertAlmostEqual(measures(result)["volume"], (3-cut)*.5)
            self.assertEqual(measures(result)["euler_characteristic"], 2)

    def test_uniform_ties_and_empty(self):
        grid = replace(self.grid, density=(((.5, .5),),))
        self.assertAlmostEqual(measures(extract_subcell_surface(grid))["volume"], .5)
        with self.assertRaisesRegex(ValueError, "no samples"):
            extract_subcell_surface(grid, .51)
        for invalid in (-1., 1.1, float("nan")):
            with self.assertRaises(ValueError):
                extract_subcell_surface(grid, invalid)

    def test_all_nonempty_binary_cube_patterns(self):
        for pattern in range(1, 256):
            density = [[[float((pattern >> (x+2*y+4*z)) & 1) for x in range(2)]
                        for y in range(2)] for z in range(2)]
            grid = DensityGrid3D(2, 2, 2, (0.,)*3, (.5,)*3, (1.,)*3, density)
            result = measures(extract_subcell_surface(grid))
            self.assertGreater(result["volume"], 0.)
            self.assertLessEqual(result["volume"], 1.+1.e-12)

    def test_hole_neck_and_patch_replay(self):
        grid, data = fixture()
        with tempfile.TemporaryDirectory() as directory:
            result = compare("fixture", grid, data, Path(directory))["subcell"]
        self.assertEqual(result["surface_components"], 1)
        self.assertEqual(result["euler_characteristic"], 0)
        self.assertAlmostEqual(result["patch_areas"]["load"], .0108)
        self.assertAlmostEqual(result["volume"], .087375)


if __name__ == "__main__":
    unittest.main()

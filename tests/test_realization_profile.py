import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
sys.path.insert(0, str(ROOT / "tests"))

from density_input import DensityGrid2D
from test_density_input import write_fixture
from realization_profile import extract_profile, profile_from_vtu


class RealizationProfileTests(unittest.TestCase):
    def test_integrates_vtu_threshold_loop_area_and_physical_spacing(self):
        with tempfile.TemporaryDirectory() as directory:
            grid_path = write_fixture(Path(directory) / "density.vtu")
            profile = profile_from_vtu(grid_path, threshold=0.75)

        self.assertEqual(profile.mask, ((0, 1),))
        self.assertEqual(profile.retained_cells, 1)
        self.assertAlmostEqual(profile.area, 1.0)
        self.assertEqual(len(profile.loops), 1)
        self.assertEqual(profile.loops[0].points, (
            (1.0, 0.0), (2.0, 0.0), (2.0, 1.0),
            (1.0, 1.0), (1.0, 0.0),
        ))

    def test_maps_loops_to_anisotropic_grid_with_nonzero_origin(self):
        grid = DensityGrid2D(
            nx=2, ny=2, origin=(2.0, -1.0), spacing=(0.5, 0.25),
            dimensions=(1.0, 0.5), density=((1.0, 1.0), (1.0, 1.0)),
        )
        profile = extract_profile(grid, threshold=0.5)

        self.assertAlmostEqual(profile.area, 0.5)
        self.assertAlmostEqual(profile.loops[0].signed_area, 0.5)
        self.assertEqual(profile.loops[0].points[0], (2.0, -1.0))
        self.assertEqual(profile.loops[0].points[-1], (2.0, -1.0))
        self.assertEqual(profile.loops[0].points[4], (3.0, -0.5))

    def test_preserves_exterior_and_hole_loop_orientation(self):
        grid = DensityGrid2D(
            nx=3, ny=3, origin=(0.0, 0.0), spacing=(2.0, 2.0),
            dimensions=(6.0, 6.0),
            density=((1.0, 1.0, 1.0), (1.0, 0.0, 1.0),
                     (1.0, 1.0, 1.0)),
        )
        profile = extract_profile(grid, threshold=0.5)

        self.assertEqual(len(profile.loops), 2)
        self.assertEqual(sorted(loop.signed_area for loop in profile.loops),
                         [-4.0, 36.0])
        self.assertAlmostEqual(profile.area, 32.0)
        self.assertEqual(sum(loop.is_hole for loop in profile.loops), 1)

    def test_rejects_disconnected_and_point_contact_realizations(self):
        for densities in (
            ((1.0, 0.0, 1.0),),
            ((1.0, 0.0), (0.0, 1.0)),
        ):
            ny, nx = len(densities), len(densities[0])
            grid = DensityGrid2D(
                nx=nx, ny=ny, origin=(0.0, 0.0), spacing=(1.0, 1.0),
                dimensions=(float(nx), float(ny)), density=densities,
            )
            with self.subTest(densities=densities):
                with self.assertRaisesRegex(ValueError, "component|point contact"):
                    extract_profile(grid, threshold=0.5)


if __name__ == "__main__":
    unittest.main()

import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "realization"))
from density_grid_3d import DensityGrid3D
from voxel_controls import apply_controls, feature_check, measure


def grid(values):
    nx, ny, nz = len(values[0][0]), len(values[0]), len(values)
    return DensityGrid3D(nx, ny, nz, (0., 0., 0.), (1., 2., 3.),
                         (float(nx), 2.*ny, 3.*nz), values)


class VoxelControlsTests(unittest.TestCase):
    def test_fill_enclosed_hole_and_measure(self):
        values = tuple(tuple(tuple(float((x, y, z) != (1, 1, 1))
                                   for x in range(3)) for y in range(3)) for z in range(3))
        result, surface, report = apply_controls(grid(values), fill_holes_at_most=1)
        self.assertEqual(result.density[1][1][1], 1.)
        operation = report["operations"][0]
        self.assertEqual(operation["changed_volume"], 6.)
        self.assertEqual(operation["volume_change"], 6.)
        self.assertEqual(report["final"]["volume"], 162.)
        self.assertEqual(report["final"]["surface_area"], 198.)
        self.assertTrue(surface.triangles)

    def test_remove_and_protect_components(self):
        source = grid((((1., 1., 0., 1.),),))
        result, _, report = apply_controls(source, remove_below=2)
        self.assertEqual(result.density[0][0], (1., 1., 0., 0.))
        self.assertEqual(report["operations"][0]["changed_volume"], 6.)
        protected, _, report = apply_controls(source, remove_below=2, protected=[(3, 0, 0)])
        self.assertEqual(protected.density[0][0][-1], 1.)
        self.assertEqual(report["operations"][0]["changed_volume"], 0.)

    def test_feature_proxy_and_smoothing(self):
        source = grid((((1., 1., 1.),),))
        cells = {(x, 0, 0) for x in range(3)}
        self.assertEqual(measure(cells, (1., 2., 3.))["volume"], 18.)
        self.assertEqual(feature_check(cells, (1., 2., 3.), 3.)["removed_cells"], 3)
        with self.assertRaisesRegex(ValueError, "each axis"):
            feature_check(cells, (1., 2., 3.), 1.)
        result, _, report = apply_controls(source, smoothing_steps=1, protected=cells,
                                           feature_radius=3.)
        self.assertEqual(result.density, source.density)
        self.assertEqual(report["operations"][0]["changed_volume"], 0.)

    def test_smoothing_removes_single_protrusion(self):
        values = tuple(tuple(tuple(float(x < 3 or (y == 1 and z == 1))
                                   for x in range(4)) for y in range(3)) for z in range(3))
        result, _, report = apply_controls(grid(values), smoothing_steps=1)
        self.assertEqual(result.density[1][1][3], 0.)
        self.assertEqual(report["operations"][0]["changed_volume"], 6.)
        self.assertLess(report["operations"][0]["area_change"], 0.)

    def test_face_protection_preserves_an_internal_void(self):
        values = tuple(tuple(tuple(float((x, y, z) != (1, 1, 1))
                                   for x in range(3)) for y in range(3)) for z in range(3))
        source = grid(values)
        result, _, report = apply_controls(source, fill_holes_at_most=1,
                                             protected_faces=[(0, 1, 1, "x_max")])
        self.assertEqual(result.density, source.density)
        self.assertEqual(report["operations"][0]["protected_faces"], 1)
        self.assertTrue(report["operations"][0]["topology_validated"])
        with self.assertRaisesRegex(ValueError, "exposed"):
            apply_controls(source, protected_faces=[(0, 0, 0, "x_max")])

    def test_intermediate_nonmanifold_result_is_rejected(self):
        # Smoothing leaves four components of sizes 1, 8, 6 and 1.
        # Removing the singletons would hide the intermediate contact.
        rows = ("01001", "11011", "10000", "00111", "11101", "10111",
                "00010", "10001", "11001", "11010", "00011", "01010")
        source = grid(tuple(tuple(tuple(map(float, row)) for row in rows[i:i+4])
                            for i in range(0, len(rows), 4)))
        with self.assertRaisesRegex(ValueError, "non-manifold"):
            apply_controls(source, smoothing_steps=1, remove_below=2)

    def test_invalid_protection(self):
        with self.assertRaisesRegex(ValueError, "protected"):
            apply_controls(grid((((1., 0.),),)), protected=[(1, 0, 0)])


if __name__ == "__main__":
    unittest.main()

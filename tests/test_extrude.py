import math
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))

from extrude import (  # noqa: E402
    TriangulatedSurface,
    extrude_planar_profile,
    read_ascii_stl,
    validate_closed_surface,
    write_ascii_stl,
)
from density_input import DensityGrid2D  # noqa: E402
from realization_profile import extract_profile  # noqa: E402


class PlanarExtrusionTests(unittest.TestCase):
    def make_profile(self, mask, spacing=(1.0, 1.0), origin=(0.0, 0.0)):
        ny, nx = len(mask), len(mask[0])
        density = tuple(tuple(float(value) for value in row) for row in mask)
        grid = DensityGrid2D(
            nx, ny, origin, spacing,
            (nx * spacing[0], ny * spacing[1]), density,
        )
        return extract_profile(grid, threshold=0.5)

    def extrude(self, mask, thickness=0.25, spacing=(1.0, 1.0),
                origin=(0.0, 0.0)):
        profile = self.make_profile(mask, spacing, origin)
        return extrude_planar_profile(profile, thickness)

    def test_rectangle_extrudes_to_closed_positive_volume_prism(self):
        mask = [[1, 1, 1], [1, 1, 1]]
        mesh = self.extrude(mask)

        volume = validate_closed_surface(mesh)
        self.assertAlmostEqual(volume, 6.0 * 0.25, places=12)
        self.assertEqual(len(mesh.triangles), 44)

    def test_hollow_profile_extrudes_with_correct_void_volume(self):
        mask = [[1, 1, 1], [1, 0, 1], [1, 1, 1]]
        mesh = self.extrude(mask, thickness=0.4)

        volume = validate_closed_surface(mesh)
        self.assertAlmostEqual(volume, 8.0 * 0.4, places=12)
        self.assertEqual(len(mesh.triangles), 64)

    def test_physical_spacing_and_origin_are_preserved(self):
        mesh = self.extrude(
            [[1, 1, 1], [1, 1, 1]], thickness=0.25,
            spacing=(0.5, 2.0), origin=(3.0, -2.0),
        )

        self.assertAlmostEqual(validate_closed_surface(mesh), 1.5, places=12)
        self.assertAlmostEqual(min(point[0] for point in mesh.vertices), 3.0)
        self.assertAlmostEqual(max(point[0] for point in mesh.vertices), 4.5)
        self.assertAlmostEqual(min(point[1] for point in mesh.vertices), -2.0)
        self.assertAlmostEqual(max(point[1] for point in mesh.vertices), 2.0)

    def test_surface_validator_rejects_open_or_reversed_meshes(self):
        mesh = self.extrude([[1, 1], [1, 1]])
        with self.assertRaisesRegex(ValueError, "watertight"):
            validate_closed_surface(
                TriangulatedSurface(mesh.vertices, mesh.triangles[:-1])
            )
        reversed_one = (mesh.triangles[0][0], mesh.triangles[0][2],
                        mesh.triangles[0][1])
        with self.assertRaisesRegex(ValueError, "watertight"):
            validate_closed_surface(
                TriangulatedSurface((mesh.vertices),
                                    (reversed_one, *mesh.triangles[1:]))
            )
        reversed_all = tuple((triangle[0], triangle[2], triangle[1])
                             for triangle in mesh.triangles)
        with self.assertRaisesRegex(ValueError, "positive finite volume"):
            validate_closed_surface(TriangulatedSurface(mesh.vertices, reversed_all))

    def test_nonpositive_or_nonfinite_thickness_is_rejected(self):
        mask = [[1]]
        for thickness in (0.0, -0.1, math.inf, math.nan):
            with self.subTest(thickness=thickness):
                with self.assertRaisesRegex(ValueError, "thickness"):
                    extrude_planar_profile(self.make_profile(mask), thickness)

    def test_ascii_stl_round_trip_has_one_facet_per_triangle(self):
        mesh = self.extrude([[1, 1], [1, 1]], thickness=0.5)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "part.stl"
            write_ascii_stl(mesh, path)
            content = path.read_text(encoding="ascii")
            restored = read_ascii_stl(path)

        self.assertTrue(content.startswith("solid topd2\n"))
        self.assertTrue(content.rstrip().endswith("endsolid topd2"))
        self.assertEqual(content.count("facet normal"), len(mesh.triangles))
        self.assertEqual(content.count("outer loop"), len(mesh.triangles))
        self.assertEqual(len(restored.triangles), len(mesh.triangles))
        self.assertAlmostEqual(validate_closed_surface(restored),
                               validate_closed_surface(mesh), places=12)
        coordinates = []
        for line in content.splitlines():
            fields = line.strip().split()
            if fields and fields[0] == "vertex":
                coordinates.append(tuple(float(value) for value in fields[1:]))
        self.assertEqual(len(coordinates), len(mesh.triangles) * 3)
        indexed_vertices = []
        vertex_ids = {}
        triangles = []
        for offset in range(0, len(coordinates), 3):
            triangle = []
            for point in coordinates[offset:offset + 3]:
                if point not in vertex_ids:
                    vertex_ids[point] = len(indexed_vertices)
                    indexed_vertices.append(point)
                triangle.append(vertex_ids[point])
            triangles.append(tuple(triangle))
        recovered = TriangulatedSurface(tuple(indexed_vertices), tuple(triangles))
        self.assertAlmostEqual(validate_closed_surface(recovered),
                               validate_closed_surface(mesh), places=12)

    def test_ascii_stl_reader_rejects_malformed_facets(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "invalid.stl"
            path.write_text("solid bad\n  facet normal 0 0 1\nendsolid bad\n")
            with self.assertRaisesRegex(ValueError, "facet|triangle"):
                read_ascii_stl(path)


if __name__ == "__main__":
    unittest.main()

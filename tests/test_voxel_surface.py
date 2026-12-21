import tempfile
import unittest
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))

from density_grid_3d import DensityGrid3D, read_vtu_density_3d, threshold_mask  # noqa: E402
from extrude import validate_closed_surface  # noqa: E402
from voxel_surface import extract_voxel_surface  # noqa: E402


def write_ascii_hex_vtu(path, densities, *, nx, ny=1, nz=1, spacing=(1, 1, 1)):
    points = []
    point_ids = {}
    cells = []
    for z in range(nz):
        for y in range(ny):
            for x in range(nx):
                corners = ((x, y, z), (x + 1, y, z),
                           (x + 1, y + 1, z), (x, y + 1, z),
                           (x, y, z + 1), (x + 1, y, z + 1),
                           (x + 1, y + 1, z + 1), (x, y + 1, z + 1))
                ids = []
                for point in corners:
                    if point not in point_ids:
                        point_ids[point] = len(points)
                        points.append(point)
                    ids.append(point_ids[point])
                cells.append(ids)
    point_text = " ".join(str(value*h) for point in points for value, h in zip(point, spacing))
    connectivity = " ".join(str(value) for cell in cells for value in cell)
    offsets = " ".join(str(8 * (index + 1)) for index in range(len(cells)))
    types = " ".join("12" for _ in cells)
    density_text = " ".join(str(value) for value in densities)
    path.write_text(
        '<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian">'
        f'<UnstructuredGrid><Piece NumberOfPoints="{len(points)}" '
        f'NumberOfCells="{len(cells)}"><Points><DataArray type="Float64" '
        f'NumberOfComponents="3" format="ascii">{point_text}</DataArray></Points>'
        f'<Cells><DataArray type="Int32" Name="connectivity" format="ascii">'
        f'{connectivity}</DataArray><DataArray type="Int32" Name="offsets" '
        f'format="ascii">{offsets}</DataArray><DataArray type="UInt8" Name="types" '
        f'format="ascii">{types}</DataArray></Cells><CellData><DataArray '
        f'type="Float64" Name="density" format="ascii">{density_text}</DataArray>'
        '</CellData></Piece></UnstructuredGrid></VTKFile>',
        encoding="utf-8",
    )
    return path


class VoxelSurfaceTests(unittest.TestCase):
    def grid(self, rows, *, spacing=(1.0, 1.0, 1.0), origin=(0.0, 0.0, 0.0)):
        nz = len(rows)
        ny = len(rows[0])
        nx = len(rows[0][0])
        return DensityGrid3D(
            nx, ny, nz, origin, spacing,
            (nx * spacing[0], ny * spacing[1], nz * spacing[2]),
            tuple(tuple(tuple(float(value) for value in row) for row in plane)
                  for plane in rows),
        )

    def test_reads_structured_hex_cell_density_in_z_y_x_order(self):
        with tempfile.TemporaryDirectory() as directory:
            path = write_ascii_hex_vtu(
                Path(directory) / "density.vtu", [0.25, 0.5, 0.75, 1.0],
                nx=2, ny=1, nz=2,
            )
            grid = read_vtu_density_3d(path)
        self.assertEqual((grid.nx, grid.ny, grid.nz), (2, 1, 2))
        self.assertEqual(grid.density, (((0.25, 0.5),), ((0.75, 1.0),)))

    def test_threshold_ties_are_retained(self):
        grid = self.grid([[[0.49, 0.5, 0.51]]])
        self.assertEqual(threshold_mask(grid, 0.5), [[[0, 1, 1]]])

    def test_single_voxel_has_outward_closed_surface_and_physical_volume(self):
        grid = self.grid([[[1.0]]], spacing=(0.5, 2.0, 3.0),
                         origin=(4.0, -2.0, 1.5))
        surface = extract_voxel_surface(grid)
        self.assertEqual(len(surface.triangles), 12)
        self.assertAlmostEqual(validate_closed_surface(surface), 3.0)
        self.assertEqual(min(point[0] for point in surface.vertices), 4.0)
        self.assertEqual(max(point[0] for point in surface.vertices), 4.5)

    def test_face_joined_voxels_have_no_internal_face(self):
        grid = self.grid([[[1.0, 1.0]]])
        surface = extract_voxel_surface(grid)
        self.assertEqual(len(surface.triangles), 20)
        self.assertAlmostEqual(validate_closed_surface(surface), 2.0)

    def test_full_two_by_two_by_two_block_is_manifold(self):
        grid = self.grid([[[1.0, 1.0], [1.0, 1.0]],
                          [[1.0, 1.0], [1.0, 1.0]]])
        surface = extract_voxel_surface(grid)
        self.assertAlmostEqual(validate_closed_surface(surface), 8.0)

    def test_disconnected_solids_form_separate_closed_components(self):
        grid = self.grid([[[1.0, 0.0, 1.0]]])
        surface = extract_voxel_surface(grid)
        self.assertAlmostEqual(validate_closed_surface(surface), 2.0)

    def test_diagonal_contact_is_rejected_as_nonmanifold(self):
        grid = self.grid([[[1.0, 0.0], [0.0, 1.0]]])
        with self.assertRaisesRegex(ValueError, "manifold"):
            extract_voxel_surface(grid)

    def test_point_contact_is_rejected_as_nonmanifold(self):
        grid = self.grid([
            [[1.0, 0.0], [0.0, 0.0]],
            [[0.0, 0.0], [0.0, 1.0]],
        ])
        with self.assertRaisesRegex(ValueError, "manifold"):
            extract_voxel_surface(grid)

    def test_empty_thresholded_mask_is_rejected(self):
        grid = self.grid([[[0.1]]])
        with self.assertRaisesRegex(ValueError, "occupied voxel"):
            extract_voxel_surface(grid, 0.5)


if __name__ == "__main__":
    unittest.main()

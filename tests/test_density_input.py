import base64
import struct
import tempfile
import unittest
import zlib
from pathlib import Path


import sys
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from density_input import read_vtu_density, threshold_mask


def vtk_array(values, vtk_type, code, components=1):
    raw = struct.pack("<" + code * len(values), *values)
    compressed = zlib.compress(raw)
    header = struct.pack("<IIII", 1, len(raw), len(raw), len(compressed))
    encoded = base64.b64encode(header).decode() + base64.b64encode(compressed).decode()
    component_attr = (f' NumberOfComponents="{components}"'
                      if components != 1 else "")
    return (f'<DataArray type="{vtk_type}"{component_attr} format="binary">'
            f'{encoded}</DataArray>')


def write_fixture(path, *, points=None, densities=(0.25, 0.75), include_density=True,
                  point_density=False, point_values=None,
                  point_type="Float32"):
    points = points or [
        (0, 0, 0), (1, 0, 0), (2, 0, 0),
        (0, 1, 0), (1, 1, 0), (2, 1, 0),
    ]
    connectivity_values = [0, 1, 4, 3, 1, 2, 5, 4]
    if point_density:
        points = [
            (0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0),
            (1, 0, 0), (2, 0, 0), (2, 1, 0), (1, 1, 0),
        ]
        connectivity_values = [0, 1, 2, 3, 4, 5, 6, 7]
        if point_values is None:
            point_values = [densities[0]] * 4 + [densities[1]] * 4
    flat_points = [value for point in points for value in point]
    coordinate_code = {"Float32": "f", "Float64": "d"}.get(point_type)
    if coordinate_code is None:
        raise ValueError("point_type must be Float32 or Float64")
    point_data = vtk_array(flat_points, point_type, coordinate_code, 3)
    connectivity = vtk_array(connectivity_values, "Int32", "i")
    offsets = vtk_array([4, 8], "Int32", "i")
    types = vtk_array([9, 9], "UInt8", "B")
    connectivity = connectivity.replace(
        "<DataArray", '<DataArray Name="connectivity"', 1
    )
    offsets = offsets.replace("<DataArray", '<DataArray Name="offsets"', 1)
    types = types.replace("<DataArray", '<DataArray Name="types"', 1)
    density_values = point_values if point_density else densities
    density = (vtk_array(density_values, "Float64", "d")
               .replace("<DataArray", '<DataArray Name="density"', 1)
               if include_density else "")
    data_section = (f'<PointData>{density}</PointData><CellData></CellData>'
                    if point_density else f'<PointData></PointData><CellData>{density}</CellData>')
    text = (
        '<VTKFile type="UnstructuredGrid" version="0.1" '
        'byte_order="LittleEndian" compressor="vtkZLibDataCompressor">'
        f'<UnstructuredGrid><Piece NumberOfPoints="{len(points)}" NumberOfCells="2">'
        f'<Points>{point_data}</Points><Cells>'
        f'{connectivity}{offsets}{types}'
        f'</Cells>{data_section}</Piece></UnstructuredGrid></VTKFile>'
    )
    path.write_text(text)
    return path


def write_float32_regular_grid_fixture(path, nx=80, ny=40,
                                       width=2.0, height=1.0,
                                       cell_densities=None):
    """Write deal.II-like duplicated-cell points with Float32 coordinates."""
    points = []
    connectivity_values = []
    density_values = []
    for iy in range(ny):
        y0 = iy * height / ny
        y1 = (iy + 1) * height / ny
        for ix in range(nx):
            x0 = ix * width / nx
            x1 = (ix + 1) * width / nx
            start = len(points)
            points.extend(((x0, y0, 0.0), (x1, y0, 0.0),
                           (x1, y1, 0.0), (x0, y1, 0.0)))
            connectivity_values.extend((start, start + 1, start + 2,
                                        start + 3))
            value = ((ix + iy) % 2 if cell_densities is None
                     else cell_densities[iy][ix])
            density_values.extend((value,) * 4)

    point_data = vtk_array(
        [coordinate for point in points for coordinate in point],
        "Float32", "f", 3,
    )
    connectivity = vtk_array(connectivity_values, "Int32", "i").replace(
        "<DataArray", '<DataArray Name="connectivity"', 1
    )
    offsets = vtk_array([4 * (index + 1) for index in range(nx * ny)],
                        "Int32", "i").replace(
        "<DataArray", '<DataArray Name="offsets"', 1
    )
    types = vtk_array([9] * (nx * ny), "UInt8", "B").replace(
        "<DataArray", '<DataArray Name="types"', 1
    )
    density = vtk_array(density_values, "Float32", "f").replace(
        "<DataArray", '<DataArray Name="density"', 1
    )
    path.write_text(
        '<VTKFile type="UnstructuredGrid" version="0.1" '
        'byte_order="LittleEndian" compressor="vtkZLibDataCompressor">'
        f'<UnstructuredGrid><Piece NumberOfPoints="{len(points)}" '
        f'NumberOfCells="{nx * ny}"><Points>{point_data}</Points>'
        f'<Cells>{connectivity}{offsets}{types}</Cells>'
        f'<PointData>{density}</PointData><CellData></CellData>'
        '</Piece></UnstructuredGrid></VTKFile>',
        encoding="utf-8",
    )
    return path


class DensityInputTests(unittest.TestCase):
    def test_reads_compressed_binary_quad_density_in_row_major_order(self):
        with tempfile.TemporaryDirectory() as directory:
            path = write_fixture(Path(directory) / "grid.vtu")
            grid = read_vtu_density(path)

        self.assertEqual((grid.nx, grid.ny), (2, 1))
        self.assertEqual(grid.origin, (0.0, 0.0))
        self.assertEqual(grid.spacing, (1.0, 1.0))
        self.assertEqual(grid.dimensions, (2.0, 1.0))
        self.assertEqual(grid.density, ((0.25, 0.75),))

    def test_reads_dealii_point_density_with_cell_duplicated_vertices(self):
        with tempfile.TemporaryDirectory() as directory:
            path = write_fixture(Path(directory) / "point-density.vtu",
                                 point_density=True)
            grid = read_vtu_density(path)
        self.assertEqual(grid.density, ((0.25, 0.75),))

    def test_accepts_float32_quantization_on_refined_uniform_dealii_grid(self):
        with tempfile.TemporaryDirectory() as directory:
            path = write_float32_regular_grid_fixture(
                Path(directory) / "cantilever-80x40.vtu"
            )
            grid = read_vtu_density(path)

        self.assertEqual((grid.nx, grid.ny), (80, 40))
        self.assertAlmostEqual(grid.spacing[0], 2.0 / 80, places=8)
        self.assertAlmostEqual(grid.spacing[1], 1.0 / 40, places=8)
        self.assertAlmostEqual(grid.dimensions[0], 2.0)
        self.assertAlmostEqual(grid.dimensions[1], 1.0)
        self.assertEqual(grid.density[0][:4], (0.0, 1.0, 0.0, 1.0))
        self.assertEqual(grid.density[-1][-4:], (1.0, 0.0, 1.0, 0.0))

    def test_rejects_nonconstant_point_density_inside_cell(self):
        values = (0.1, 0.2, 0.3, 0.4, 0.7, 0.7, 0.7, 0.7)
        with tempfile.TemporaryDirectory() as directory:
            path = write_fixture(Path(directory) / "varying-point-density.vtu",
                                 point_density=True, point_values=values)
            with self.assertRaisesRegex(ValueError, "piecewise-constant per cell"):
                read_vtu_density(path)

    def test_threshold_mask_matches_planar_loop_row_major_contract(self):
        with tempfile.TemporaryDirectory() as directory:
            grid = read_vtu_density(write_fixture(Path(directory) / "grid.vtu"))
        self.assertEqual(threshold_mask(grid, 0.75), [[0, 1]])
        self.assertEqual(threshold_mask(grid, 0.2), [[1, 1]])

    def test_requires_density_cell_data(self):
        with tempfile.TemporaryDirectory() as directory:
            path = write_fixture(Path(directory) / "missing.vtu", include_density=False)
            with self.assertRaisesRegex(ValueError, "cell data array named density"):
                read_vtu_density(path)

    def test_rejects_nonuniform_float64_grid_spacing(self):
        points = [
            (0, 0, 0), (1, 0, 0), (3, 0, 0),
            (0, 1, 0), (1, 1, 0), (3, 1, 0),
        ]
        for point_type in ("Float64", "Float32"):
            with tempfile.TemporaryDirectory() as directory:
                path = write_fixture(
                    Path(directory) / f"nonuniform-{point_type}.vtu",
                    points=points,
                    point_type=point_type,
                )
                with self.subTest(point_type=point_type):
                    with self.assertRaisesRegex(ValueError, "uniform spacing"):
                        read_vtu_density(path)

    def test_rejects_density_outside_physical_range(self):
        with tempfile.TemporaryDirectory() as directory:
            path = write_fixture(Path(directory) / "invalid.vtu", densities=(0.2, 1.2))
            with self.assertRaisesRegex(ValueError, "density values"):
                read_vtu_density(path)

    def test_threshold_requires_a_finite_value_in_unit_interval(self):
        with tempfile.TemporaryDirectory() as directory:
            grid = read_vtu_density(write_fixture(Path(directory) / "grid.vtu"))
        for threshold in (-0.1, 1.1, float("nan")):
            with self.subTest(threshold=threshold):
                with self.assertRaisesRegex(ValueError, "threshold"):
                    threshold_mask(grid, threshold)


if __name__ == "__main__":
    unittest.main()

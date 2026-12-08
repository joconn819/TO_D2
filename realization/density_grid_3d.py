"""Read structured 3D cell-density fields from TO_D2 VTU output."""

from dataclasses import dataclass
import math
from pathlib import Path
import xml.etree.ElementTree as ET

from density_input import (
    _array_by_name,
    _close,
    _coordinate_quantization_tolerance,
    _decode_array,
    _regular_spacing,
    _unique_coordinates,
)


@dataclass(frozen=True)
class DensityGrid3D:
    """Density samples in ``density[z][y][x]`` order on a uniform box."""

    nx: int
    ny: int
    nz: int
    origin: tuple[float, float, float]
    spacing: tuple[float, float, float]
    dimensions: tuple[float, float, float]
    density: tuple[tuple[tuple[float, ...], ...], ...]


def _check_grid(grid):
    if not isinstance(grid, DensityGrid3D):
        raise ValueError("grid must be a DensityGrid3D")
    if min(grid.nx, grid.ny, grid.nz) <= 0:
        raise ValueError("density grid dimensions must be positive")
    if (not all(math.isfinite(value) for value in (*grid.origin, *grid.spacing,
                                                   *grid.dimensions)) or
            any(value <= 0.0 for value in grid.spacing) or
            any(value <= 0.0 for value in grid.dimensions)):
        raise ValueError("density grid coordinates and dimensions must be finite")
    if (len(grid.density) != grid.nz or
            any(len(plane) != grid.ny for plane in grid.density) or
            any(len(row) != grid.nx for plane in grid.density for row in plane)):
        raise ValueError("density grid shape does not match its dimensions")
    expected = tuple(count * step for count, step in
                     zip((grid.nx, grid.ny, grid.nz), grid.spacing))
    if any(not math.isclose(actual, target, rel_tol=1e-10, abs_tol=1e-12)
           for actual, target in zip(grid.dimensions, expected)):
        raise ValueError("density grid dimensions do not match spacing and cell counts")
    if any(not math.isfinite(value) or value < 0.0 or value > 1.0
           for plane in grid.density for row in plane for value in row):
        raise ValueError("density values must be finite and in [0, 1]")


def read_vtu_density_3d(path):
    """Read one uniform axis-aligned hexahedral VTU density piece.

    Cell data named ``density`` is preferred. Piecewise-constant point data is
    accepted for compatibility with deal.II's duplicated-cell output. Cell
    topology is reordered into the stable ``[z][y][x]`` grid convention.
    """
    try:
        root = ET.parse(Path(path)).getroot()
    except (OSError, ET.ParseError) as error:
        raise ValueError(f"cannot read VTU file: {error}") from error
    if root.tag != "VTKFile" or root.attrib.get("type") != "UnstructuredGrid":
        raise ValueError("VTU input must contain an UnstructuredGrid")
    if root.attrib.get("byte_order", "LittleEndian") != "LittleEndian":
        raise ValueError("only little-endian VTU arrays are supported")
    compressor = root.attrib.get("compressor")
    pieces = root.findall("./UnstructuredGrid/Piece")
    if len(pieces) != 1:
        raise ValueError("VTU input must contain exactly one mesh piece")
    piece = pieces[0]

    points_array = piece.find("./Points/DataArray")
    if points_array is None:
        raise ValueError("VTU input has no point coordinates")
    if int(points_array.attrib.get("NumberOfComponents", "1")) != 3:
        raise ValueError("VTU points must have three coordinate components")
    raw_points = _decode_array(points_array, compressor)
    if len(raw_points) % 3:
        raise ValueError("VTU point array does not contain coordinate triples")
    points = [tuple(float(value) for value in raw_points[index:index + 3])
              for index in range(0, len(raw_points), 3)]
    if not points or any(not math.isfinite(value)
                         for point in points for value in point):
        raise ValueError("VTU point coordinates must be finite and non-empty")

    axes = [_unique_coordinates([point[axis] for point in points])
            for axis in range(3)]
    coordinate_type = points_array.attrib.get("type")
    tolerances = [_coordinate_quantization_tolerance(axis, coordinate_type)
                  for axis in axes]
    spacings = tuple(_regular_spacing(axes[axis], "xyz"[axis], tolerances[axis])
                     for axis in range(3))
    nx, ny, nz = (len(axis) - 1 for axis in axes)
    if len({point for point in points}) != (nx + 1) * (ny + 1) * (nz + 1):
        raise ValueError("VTU points do not form a complete rectangular grid")
    index_by_axis = [dict((value, index) for index, value in enumerate(axis))
                     for axis in axes]

    cells = piece.find("Cells")
    arrays = {
        name: _array_by_name(cells, name)
        for name in ("connectivity", "offsets", "types")
    }
    if any(array is None for array in arrays.values()):
        raise ValueError("VTU cell connectivity, offsets, and types are required")
    connectivity = [int(value) for value in _decode_array(arrays["connectivity"], compressor)]
    offsets = [int(value) for value in _decode_array(arrays["offsets"], compressor)]
    types = [int(value) for value in _decode_array(arrays["types"], compressor)]
    expected_cells = nx * ny * nz
    if len(offsets) != expected_cells or len(types) != expected_cells:
        raise ValueError("VTU cell count does not match the structured grid")
    if any(cell_type != 12 for cell_type in types):
        raise ValueError("VTU realization input requires 3D hexahedron cells")

    cell_data = piece.find("CellData")
    point_data = piece.find("PointData")
    density_array = _array_by_name(cell_data, "density")
    density_is_point_data = density_array is None
    if density_is_point_data:
        density_array = _array_by_name(point_data, "density")
    if density_array is None:
        raise ValueError("VTU requires a cell data array named density")
    if int(density_array.attrib.get("NumberOfComponents", "1")) != 1:
        raise ValueError("VTU density must be a scalar array")
    density_values = [float(value) for value in
                      _decode_array(density_array, compressor)]
    expected_values = len(points) if density_is_point_data else expected_cells
    if len(density_values) != expected_values:
        raise ValueError("VTU density count does not match point or cell data")
    if any(not math.isfinite(value) or value < 0.0 or value > 1.0
           for value in density_values):
        raise ValueError("VTU density values must be finite and in [0, 1]")

    density = [[[None for _ in range(nx)] for _ in range(ny)]
               for _ in range(nz)]
    start = 0
    for cell_index, offset in enumerate(offsets):
        if offset <= start or offset > len(connectivity):
            raise ValueError("VTU cell offsets are invalid")
        point_ids = connectivity[start:offset]
        start = offset
        if len(point_ids) != 8 or any(
                point_id < 0 or point_id >= len(points) for point_id in point_ids):
            raise ValueError("VTU realization input requires valid eight-node hexes")
        vertices = [points[point_id] for point_id in point_ids]
        coordinates = [_unique_coordinates([point[axis] for point in vertices])
                       for axis in range(3)]
        if any(len(axis) != 2 for axis in coordinates):
            raise ValueError("VTU hex cells must be axis-aligned boxes")
        for axis in range(3):
            if abs(coordinates[axis][1] - coordinates[axis][0] - spacings[axis]) > tolerances[axis]:
                raise ValueError("VTU cells must match regular grid spacing")
        expected_corners = {
            (x, y, z) for x in coordinates[0]
            for y in coordinates[1] for z in coordinates[2]
        }
        if set(vertices) != expected_corners:
            raise ValueError("VTU hex cells must have eight distinct corner points")
        try:
            ix, iy, iz = (index_by_axis[axis][coordinates[axis][0]]
                          for axis in range(3))
        except KeyError as error:
            raise ValueError("VTU hex cell lies outside the structured grid") from error
        if ix >= nx or iy >= ny or iz >= nz:
            raise ValueError("VTU hex cell lies outside the structured grid")
        if density[iz][iy][ix] is not None:
            raise ValueError("VTU contains duplicate structured grid cells")
        if density_is_point_data:
            values = [density_values[point_id] for point_id in point_ids]
            if any(not _close(value, values[0], 1.0) for value in values[1:]):
                raise ValueError("point density must be piecewise-constant per cell")
            cell_density = values[0]
        else:
            cell_density = density_values[cell_index]
        density[iz][iy][ix] = cell_density
    if start != len(connectivity):
        raise ValueError("VTU cell offsets do not consume connectivity")
    if any(value is None for plane in density for row in plane for value in row):
        raise ValueError("VTU does not contain every cell in the structured grid")

    grid = DensityGrid3D(
        nx, ny, nz,
        tuple(axis[0] for axis in axes),
        spacings,
        tuple(axis[-1] - axis[0] for axis in axes),
        tuple(tuple(tuple(row) for row in plane) for plane in density),
    )
    _check_grid(grid)
    return grid


def threshold_mask(grid, threshold=0.5):
    """Return binary occupancy in ``[z][y][x]`` order; ties are retained."""
    _check_grid(grid)
    if not math.isfinite(threshold) or not 0.0 <= threshold <= 1.0:
        raise ValueError("threshold must be finite and in [0, 1]")
    return [[[int(value >= threshold) for value in row]
             for row in plane] for plane in grid.density]

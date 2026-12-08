"""Read a structured 2D cell-density field from TO_D2 VTU output."""

import base64
from dataclasses import dataclass
import math
from pathlib import Path
import struct
import xml.etree.ElementTree as ET
import zlib


_VTK_TYPES = {
    "Float32": "f",
    "Float64": "d",
    "Int32": "i",
    "UInt8": "B",
    "UInt32": "I",
    "Int64": "q",
}


@dataclass(frozen=True)
class DensityGrid2D:
    """Cell densities and geometry in row-major ``density[y][x]`` order."""

    nx: int
    ny: int
    origin: tuple[float, float]
    spacing: tuple[float, float]
    dimensions: tuple[float, float]
    density: tuple[tuple[float, ...], ...]


def _decode_array(array, compressor):
    vtk_type = array.attrib.get("type")
    if vtk_type not in _VTK_TYPES:
        raise ValueError(f"unsupported VTK data type: {vtk_type}")
    code = _VTK_TYPES[vtk_type]
    width = struct.calcsize("<" + code)
    data_format = array.attrib.get("format", "ascii")
    if data_format == "ascii":
        try:
            values = [float(v) if code in ("f", "d") else int(v)
                      for v in (array.text or "").split()]
        except ValueError as error:
            raise ValueError("invalid ASCII VTK data array") from error
        return values
    if data_format != "binary":
        raise ValueError(f"unsupported VTK data format: {data_format}")

    encoded = "".join((array.text or "").split())
    if len(encoded) < 8:
        raise ValueError("truncated binary VTK data array")
    try:
        first_word = base64.b64decode(encoded[:8], validate=True)
        (number_of_blocks,) = struct.unpack("<I", first_word[:4])
        if compressor == "vtkZLibDataCompressor":
            if number_of_blocks == 0:
                raise ValueError("empty compressed VTK data array")
            header_bytes = 12 + 4 * number_of_blocks
            header_chars = 4 * ((header_bytes + 2) // 3)
            header = base64.b64decode(encoded[:header_chars], validate=True)
            payload = base64.b64decode(encoded[header_chars:], validate=True)
            unpacked = struct.unpack_from(
                "<" + "I" * (3 + number_of_blocks), header
            )
            _, block_size, last_block_size = unpacked[:3]
            compressed_sizes = unpacked[3:]
            chunks = []
            offset = 0
            for compressed_size in compressed_sizes:
                end = offset + compressed_size
                if end > len(payload):
                    raise ValueError("truncated compressed VTK data array")
                chunks.append(zlib.decompress(payload[offset:end]))
                offset = end
            if offset != len(payload):
                raise ValueError("unexpected trailing compressed VTK data")
            for index, chunk in enumerate(chunks):
                expected = (last_block_size if index + 1 == len(chunks)
                            else block_size)
                if len(chunk) != expected:
                    raise ValueError("compressed VTK block has an invalid size")
            raw = b"".join(chunks)
        elif compressor in (None, ""):
            raw = base64.b64decode(encoded, validate=True)
        else:
            raise ValueError(f"unsupported VTK compressor: {compressor}")
    except (ValueError, struct.error, zlib.error) as error:
        if isinstance(error, ValueError) and str(error).startswith((
            "empty compressed", "truncated", "unexpected", "compressed VTK",
            "unsupported VTK compressor",
        )):
            raise
        raise ValueError("invalid binary VTK data array") from error
    if len(raw) % width:
        raise ValueError("binary VTK data array has an invalid byte count")
    return [item[0] for item in struct.iter_unpack("<" + code, raw)]


def _array_by_name(parent, name):
    if parent is None:
        return None
    for array in parent.findall("DataArray"):
        if array.attrib.get("Name") == name:
            return array
    return None


def _close(a, b, scale):
    return abs(a - b) <= max(1.0, scale) * 1e-9


def _unique_coordinates(values):
    result = []
    for value in sorted(values):
        if not result or not _close(value, result[-1], max(abs(value), abs(result[-1]))):
            result.append(value)
    return result


def _regular_spacing(coordinates, axis, coordinate_tolerance):
    if len(coordinates) < 2:
        raise ValueError(f"VTU mesh must span at least one cell in {axis}")
    steps = [coordinates[i + 1] - coordinates[i]
             for i in range(len(coordinates) - 1)]
    spacing = (coordinates[-1] - coordinates[0]) / (len(coordinates) - 1)
    if spacing <= 0.0 or any(
        abs(step - spacing) > coordinate_tolerance for step in steps
    ):
        raise ValueError(f"VTU grid requires uniform spacing along {axis}")
    return spacing


def _coordinate_quantization_tolerance(coordinates, vtk_type):
    """Bound coordinate differences introduced by the VTU point scalar type."""
    scale = max(1.0, abs(coordinates[0]), abs(coordinates[-1]))
    if vtk_type == "Float32":
        # Adjacent intervals combine rounding errors from both endpoints.
        return 2.0 * 2.0**-23 * scale
    return scale * 1e-9


def read_vtu_density(path):
    """Read and validate a regular axis-aligned 2D quad cell-density grid.

    TO_D2 deal.II outputs use VTK XML unstructured grids with compressed
    inline-binary arrays. ASCII arrays and uncompressed binary arrays are also
    accepted. Point-density data, 3D cells, nonuniform grids, and non-quad
    cells are rejected so realization never silently changes the field.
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
    point_components = int(points_array.attrib.get("NumberOfComponents", "1"))
    if point_components != 3:
        raise ValueError("VTU points must have three coordinate components")
    raw_points = _decode_array(points_array, compressor)
    if len(raw_points) % 3:
        raise ValueError("VTU point array does not contain coordinate triples")
    points = [tuple(float(v) for v in raw_points[i:i + 3])
              for i in range(0, len(raw_points), 3)]
    if not points or any(not math.isfinite(v) for point in points for v in point):
        raise ValueError("VTU point coordinates must be finite and non-empty")
    z_values = [point[2] for point in points]
    if not all(_close(z, z_values[0], max(abs(z), abs(z_values[0]))) for z in z_values):
        raise ValueError("VTU input must be a planar 2D mesh")
    xs = _unique_coordinates([point[0] for point in points])
    ys = _unique_coordinates([point[1] for point in points])
    coordinate_type = points_array.attrib.get("type")
    x_tolerance = _coordinate_quantization_tolerance(xs, coordinate_type)
    y_tolerance = _coordinate_quantization_tolerance(ys, coordinate_type)
    dx = _regular_spacing(xs, "x", x_tolerance)
    dy = _regular_spacing(ys, "y", y_tolerance)
    nx, ny = len(xs) - 1, len(ys) - 1
    if len({(point[0], point[1]) for point in points}) != (nx + 1) * (ny + 1):
        raise ValueError("VTU points do not form a complete rectangular grid")

    cells = piece.find("Cells")
    connectivity_array = _array_by_name(cells, "connectivity")
    offsets_array = _array_by_name(cells, "offsets")
    types_array = _array_by_name(cells, "types")
    if any(array is None for array in (connectivity_array, offsets_array, types_array)):
        raise ValueError("VTU cell connectivity, offsets, and types are required")
    connectivity = [int(v) for v in _decode_array(connectivity_array, compressor)]
    offsets = [int(v) for v in _decode_array(offsets_array, compressor)]
    cell_types = [int(v) for v in _decode_array(types_array, compressor)]
    if len(offsets) != nx * ny or len(cell_types) != len(offsets):
        raise ValueError("VTU cell count does not match the structured grid")
    if any(cell_type != 9 for cell_type in cell_types):
        raise ValueError("VTU realization input requires 2D quad cells")

    cell_data = piece.find("CellData")
    point_data = piece.find("PointData")
    density_array = _array_by_name(cell_data, "density")
    density_is_point_data = density_array is None
    if density_is_point_data:
        density_array = _array_by_name(point_data, "density")
    if density_array is None:
        raise ValueError(
            "VTU requires a cell data array named density or piecewise-constant "
            "point data named density"
        )
    if int(density_array.attrib.get("NumberOfComponents", "1")) != 1:
        raise ValueError("VTU density must be a scalar cell data array")
    density_values = [float(v) for v in _decode_array(density_array, compressor)]
    expected_density_count = len(points) if density_is_point_data else len(offsets)
    if len(density_values) != expected_density_count:
        raise ValueError("VTU density count does not match its point or cell data")
    if any(not math.isfinite(v) or v < 0.0 or v > 1.0 for v in density_values):
        raise ValueError("VTU density values must be finite and in [0, 1]")

    x_index = {value: index for index, value in enumerate(xs)}
    y_index = {value: index for index, value in enumerate(ys)}
    density_grid = [[None for _ in range(nx)] for _ in range(ny)]
    start = 0
    for cell_index, offset in enumerate(offsets):
        if offset < start or offset > len(connectivity):
            raise ValueError("VTU cell offsets are invalid")
        ids = connectivity[start:offset]
        start = offset
        if len(ids) != 4 or any(point_id < 0 or point_id >= len(points) for point_id in ids):
            raise ValueError("VTU realization input requires valid four-node quads")
        vertices = [points[point_id] for point_id in ids]
        cell_xs = _unique_coordinates([point[0] for point in vertices])
        cell_ys = _unique_coordinates([point[1] for point in vertices])
        if len(cell_xs) != 2 or len(cell_ys) != 2:
            raise ValueError("VTU quad cells must be axis-aligned rectangles")
        if (abs((cell_xs[1] - cell_xs[0]) - dx) > x_tolerance or
                abs((cell_ys[1] - cell_ys[0]) - dy) > y_tolerance):
            raise ValueError("VTU cells must match the regular grid spacing")
        expected_corners = {
            (cell_xs[0], cell_ys[0]), (cell_xs[1], cell_ys[0]),
            (cell_xs[1], cell_ys[1]), (cell_xs[0], cell_ys[1]),
        }
        if {(point[0], point[1]) for point in vertices} != expected_corners:
            raise ValueError("VTU quad cells must have four distinct corner points")
        ix = x_index.get(cell_xs[0])
        iy = y_index.get(cell_ys[0])
        if ix is None or iy is None or ix >= nx or iy >= ny:
            raise ValueError("VTU quad cell lies outside the structured grid")
        if density_grid[iy][ix] is not None:
            raise ValueError("VTU contains duplicate structured grid cells")
        if density_is_point_data:
            point_values = [density_values[point_id] for point_id in ids]
            cell_value = point_values[0]
            if any(not _close(value, cell_value, 1.0) for value in point_values[1:]):
                raise ValueError(
                    "point density must be piecewise-constant per cell for realization"
                )
        else:
            cell_value = density_values[cell_index]
        density_grid[iy][ix] = cell_value
    if start != len(connectivity) or any(
        value is None for row in density_grid for value in row
    ):
        raise ValueError("VTU does not contain each structured grid cell exactly once")

    return DensityGrid2D(
        nx=nx,
        ny=ny,
        origin=(xs[0], ys[0]),
        spacing=(dx, dy),
        dimensions=(nx * dx, ny * dy),
        density=tuple(tuple(float(value) for value in row) for row in density_grid),
    )


def threshold_mask(grid, threshold=0.5):
    """Convert density to a row-major binary cell mask using ``rho >= t``."""
    if not math.isfinite(threshold) or not 0.0 <= threshold <= 1.0:
        raise ValueError("threshold must be finite and in [0, 1]")
    return [[int(value >= threshold) for value in row] for row in grid.density]

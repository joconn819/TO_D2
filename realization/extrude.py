"""Extrude a planar retained-cell profile into a closed triangle surface."""

from collections import defaultdict
from dataclasses import dataclass
import math
from pathlib import Path

from realization_profile import PlanarProfile


Point3D = tuple[float, float, float]
Triangle = tuple[int, int, int]


@dataclass(frozen=True)
class TriangulatedSurface:
    """Indexed triangle surface suitable for STL export and validation."""

    vertices: tuple[Point3D, ...]
    triangles: tuple[Triangle, ...]


def _cross(a: Point3D, b: Point3D) -> Point3D:
    return (a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0])


def _subtract(a: Point3D, b: Point3D) -> Point3D:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _add_vertex(point: Point3D, vertices: list[Point3D], lookup: dict[Point3D, int]) -> int:
    index = lookup.get(point)
    if index is None:
        index = len(vertices)
        vertices.append(point)
        lookup[point] = index
    return index


def extrude_planar_profile(
    profile: PlanarProfile, thickness: float
) -> TriangulatedSurface:
    """Extrude the retained grid cells and oriented boundary loops.

    Each retained rectangle contributes two triangles to each cap. Each
    oriented loop edge contributes an outward-facing side quad, including the
    clockwise loops around holes. Profile coordinates are already physical;
    the solid occupies ``z=0`` through ``z=thickness``.
    """
    if not isinstance(profile, PlanarProfile):
        raise ValueError("profile must be a PlanarProfile")
    if not math.isfinite(thickness) or thickness <= 0.0:
        raise ValueError("extrusion thickness must be positive and finite")
    if (profile.nx <= 0 or profile.ny <= 0 or len(profile.mask) != profile.ny or
            any(len(row) != profile.nx for row in profile.mask)):
        raise ValueError("profile mask shape does not match its dimensions")
    if not profile.loops:
        raise ValueError("profile must have oriented physical boundary loops")

    vertices: list[Point3D] = []
    lookup: dict[Point3D, int] = {}
    triangles: list[Triangle] = []

    def vertex(x: float, y: float, z: float) -> int:
        point = (float(x), float(y), float(z))
        return _add_vertex(point, vertices, lookup)

    # Cell caps use physical coordinates from the same origin and spacing as
    # the loop edges, so shared vertices remain exactly indexed together.
    dx, dy = profile.spacing
    ox, oy = profile.origin
    for j, row in enumerate(profile.mask):
        for i, retained in enumerate(row):
            if retained != 1:
                if retained != 0:
                    raise ValueError("profile mask values must be binary")
                continue
            x0, x1 = ox + i * dx, ox + (i + 1) * dx
            y0, y1 = oy + j * dy, oy + (j + 1) * dy
            b00, b10 = vertex(x0, y0, 0.0), vertex(x1, y0, 0.0)
            b11, b01 = vertex(x1, y1, 0.0), vertex(x0, y1, 0.0)
            t00, t10 = vertex(x0, y0, thickness), vertex(x1, y0, thickness)
            t11, t01 = vertex(x1, y1, thickness), vertex(x0, y1, thickness)
            # Bottom faces point down; top faces point up.
            triangles.extend(((b00, b11, b10), (b00, b01, b11),
                              (t00, t10, t11), (t00, t11, t01)))

    for loop in profile.loops:
        points = loop.points
        if len(points) < 4 or points[0] != points[-1]:
            raise ValueError("physical boundary loops must be closed")
        if (loop.is_hole and loop.signed_area >= 0.0) or (
                not loop.is_hole and loop.signed_area <= 0.0):
            raise ValueError("physical boundary loop orientation is inconsistent")
        for start, end in zip(points, points[1:]):
            if start == end:
                raise ValueError("physical boundary loop has a zero-length edge")
            x0, y0 = start
            x1, y1 = end
            b0, b1 = vertex(x0, y0, 0.0), vertex(x1, y1, 0.0)
            t1, t0 = vertex(x1, y1, thickness), vertex(x0, y0, thickness)
            # The loop keeps material to its left, so this winding points
            # outward from the solid (and into any enclosed hole).
            triangles.extend(((b0, b1, t1), (b0, t1, t0)))

    surface = TriangulatedSurface(tuple(vertices), tuple(triangles))
    validate_closed_surface(surface)
    return surface


def validate_closed_surface(surface: TriangulatedSurface) -> float:
    """Validate edge closure, consistent winding, and positive signed volume.

    Returns the oriented enclosed volume. Every indexed undirected edge must
    occur exactly twice, once in each direction; degenerate and inward-wound
    surfaces are rejected.
    """
    if not isinstance(surface, TriangulatedSurface) or not surface.triangles:
        raise ValueError("surface must contain triangles")
    edge_directions: dict[tuple[int, int], list[int]] = defaultdict(lambda: [0, 0])
    six_volume = 0.0
    for triangle in surface.triangles:
        if len(set(triangle)) != 3 or any(
                index < 0 or index >= len(surface.vertices) for index in triangle):
            raise ValueError("surface contains an invalid triangle index")
        a, b, c = (surface.vertices[index] for index in triangle)
        cross = _cross(_subtract(b, a), _subtract(c, a))
        if sum(component * component for component in cross) <= 0.0:
            raise ValueError("surface contains a degenerate triangle")
        for start, end in zip(triangle, triangle[1:] + triangle[:1]):
            key = (min(start, end), max(start, end))
            edge_directions[key][0 if start < end else 1] += 1
        six_volume += sum(a[i] * _cross(b, c)[i] for i in range(3))

    if any(counts != [1, 1] for counts in edge_directions.values()):
        raise ValueError("surface is not a consistently oriented watertight manifold")
    volume = six_volume / 6.0
    if not math.isfinite(volume) or volume <= 0.0:
        raise ValueError("surface must enclose a positive finite volume")
    return volume


def write_ascii_stl(surface: TriangulatedSurface, path: str | Path) -> None:
    """Write the validated triangle surface as an ASCII STL file."""
    validate_closed_surface(surface)
    lines = ["solid topd2"]
    for triangle in surface.triangles:
        a, b, c = (surface.vertices[index] for index in triangle)
        normal = _cross(_subtract(b, a), _subtract(c, a))
        norm = math.sqrt(sum(value * value for value in normal))
        normal = tuple(value / norm for value in normal)
        lines.append("  facet normal " + " ".join(format(value, ".17g")
                                                  for value in normal))
        lines.append("    outer loop")
        for point in (a, b, c):
            lines.append("      vertex " + " ".join(format(value, ".17g")
                                                     for value in point))
        lines.extend(("    endloop", "  endfacet"))
    lines.append("endsolid topd2")
    Path(path).write_text("\n".join(lines) + "\n", encoding="ascii")


def read_ascii_stl(path: str | Path) -> TriangulatedSurface:
    """Read this writer's ASCII STL and validate its facets and closed shell."""
    try:
        lines = Path(path).read_text(encoding="ascii").splitlines()
    except (OSError, UnicodeError) as error:
        raise ValueError(f"cannot read ASCII STL: {error}") from error
    if len(lines) < 2 or not lines[0].startswith("solid "):
        raise ValueError("ASCII STL must begin with a solid declaration")
    solid_name = lines[0][6:].strip()
    if not solid_name or lines[-1].strip() != f"endsolid {solid_name}":
        raise ValueError("ASCII STL solid declaration is not closed")

    facets: list[tuple[Point3D, Point3D, Point3D, Point3D]] = []
    index = 1
    while index < len(lines) - 1:
        if not lines[index].strip():
            index += 1
            continue
        fields = lines[index].split()
        if len(fields) != 5 or fields[:2] != ["facet", "normal"]:
            raise ValueError("ASCII STL contains a malformed facet declaration")
        try:
            normal = tuple(float(value) for value in fields[2:5])
        except ValueError as error:
            raise ValueError("ASCII STL facet normal must be numeric") from error
        if any(not math.isfinite(value) for value in normal):
            raise ValueError("ASCII STL facet normal must be finite")
        index += 1
        if index >= len(lines) - 1 or lines[index].strip() != "outer loop":
            raise ValueError("ASCII STL facet is missing its outer loop")
        index += 1
        points = []
        for _ in range(3):
            if index >= len(lines) - 1:
                raise ValueError("ASCII STL facet has fewer than three vertices")
            fields = lines[index].split()
            if len(fields) != 4 or fields[0] != "vertex":
                raise ValueError("ASCII STL facet contains a malformed vertex")
            try:
                point = tuple(float(value) for value in fields[1:4])
            except ValueError as error:
                raise ValueError("ASCII STL vertex must be numeric") from error
            if any(not math.isfinite(value) for value in point):
                raise ValueError("ASCII STL vertex coordinates must be finite")
            points.append(point)
            index += 1
        if index >= len(lines) - 1 or lines[index].strip() != "endloop":
            raise ValueError("ASCII STL facet does not close its outer loop")
        index += 1
        if index >= len(lines) - 1 or lines[index].strip() != "endfacet":
            raise ValueError("ASCII STL facet does not terminate")
        index += 1
        a, b, c = points
        cross = _cross(_subtract(b, a), _subtract(c, a))
        magnitude = math.sqrt(sum(value * value for value in cross))
        if magnitude <= 0.0:
            raise ValueError("ASCII STL contains a degenerate triangle")
        expected = tuple(value / magnitude for value in cross)
        if any(abs(actual - target) > 1e-8
               for actual, target in zip(normal, expected)):
            raise ValueError("ASCII STL facet normal disagrees with vertex winding")
        facets.append((normal, a, b, c))

    vertices: list[Point3D] = []
    lookup: dict[Point3D, int] = {}
    triangles: list[Triangle] = []
    for _, a, b, c in facets:
        triangles.append(tuple(_add_vertex(point, vertices, lookup)
                               for point in (a, b, c)))
    surface = TriangulatedSurface(tuple(vertices), tuple(triangles))
    validate_closed_surface(surface)
    return surface

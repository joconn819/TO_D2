"""Extract a watertight grid-aligned surface from a 3D density field."""

import math
from collections import defaultdict

from density_grid_3d import DensityGrid3D, threshold_mask
from extrude import TriangulatedSurface, validate_closed_surface


def _reject_nonmanifold_vertex_contacts(mask, nx, ny, nz):
    """Reject disconnected occupied octants that meet only at a grid vertex."""
    for vz in range(nz + 1):
        for vy in range(ny + 1):
            for vx in range(nx + 1):
                incident = {
                    (x, y, z)
                    for z in (vz - 1, vz) if 0 <= z < nz
                    for y in (vy - 1, vy) if 0 <= y < ny
                    for x in (vx - 1, vx) if 0 <= x < nx
                    if mask[z][y][x]
                }
                if len(incident) < 2:
                    continue
                remaining = set(incident)
                components = 0
                while remaining:
                    components += 1
                    seed = remaining.pop()
                    stack = [seed]
                    while stack:
                        x, y, z = stack.pop()
                        for neighbor in ((x - 1, y, z), (x + 1, y, z),
                                         (x, y - 1, z), (x, y + 1, z),
                                         (x, y, z - 1), (x, y, z + 1)):
                            if neighbor in remaining:
                                remaining.remove(neighbor)
                                stack.append(neighbor)
                if components > 1:
                    raise ValueError(
                        "occupied voxels meet only at an edge or point and form a non-manifold contact"
                    )


def _validate_vertex_manifold(surface):
    """Require each indexed surface vertex to have one cyclic triangle link."""
    links = defaultdict(lambda: defaultdict(set))
    for triangle in surface.triangles:
        for index in range(3):
            vertex = triangle[index]
            first = triangle[(index + 1) % 3]
            second = triangle[(index + 2) % 3]
            links[vertex][first].add(second)
            links[vertex][second].add(first)
    for link in links.values():
        if any(len(neighbors) != 2 for neighbors in link.values()):
            raise ValueError("surface has a non-manifold vertex link")
        start = next(iter(link))
        visited = {start}
        stack = [start]
        while stack:
            current = stack.pop()
            for neighbor in link[current]:
                if neighbor not in visited:
                    visited.add(neighbor)
                    stack.append(neighbor)
        if len(visited) != len(link):
            raise ValueError("surface has a disconnected non-manifold vertex link")


def extract_voxel_surface(grid: DensityGrid3D, threshold=0.5) -> TriangulatedSurface:
    """Triangulate exposed faces of threshold-retained voxels.

    The output preserves the grid's physical origin and spacing. Face-adjacent
    voxels share a watertight boundary with their internal face removed.
    Separate components are allowed; edge or point contacts are rejected.
    """
    mask = threshold_mask(grid, threshold)
    nx, ny, nz = grid.nx, grid.ny, grid.nz
    if not any(value for plane in mask for row in plane for value in row):
        raise ValueError("surface extraction requires at least one occupied voxel")
    _reject_nonmanifold_vertex_contacts(mask, nx, ny, nz)
    ox, oy, oz = grid.origin
    dx, dy, dz = grid.spacing
    vertices = []
    vertex_ids = {}
    triangles = []

    def vertex(index):
        point = (ox + index[0] * dx,
                 oy + index[1] * dy,
                 oz + index[2] * dz)
        if not all(math.isfinite(value) for value in point):
            raise ValueError("surface coordinates must be finite")
        result = vertex_ids.get(point)
        if result is None:
            result = len(vertices)
            vertices.append(point)
            vertex_ids[point] = result
        return result

    # Each face's corners are ordered counterclockwise when seen from outside.
    faces = (
        ((0, 0, 0), (0, 0, 1), (0, 1, 1), (0, 1, 0)),  # -x
        ((1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 0, 1)),  # +x
        ((0, 0, 0), (1, 0, 0), (1, 0, 1), (0, 0, 1)),  # -y
        ((0, 1, 0), (0, 1, 1), (1, 1, 1), (1, 1, 0)),  # +y
        ((0, 0, 0), (0, 1, 0), (1, 1, 0), (1, 0, 0)),  # -z
        ((0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)),  # +z
    )
    neighbors = (
        (-1, 0, 0), (1, 0, 0),
        (0, -1, 0), (0, 1, 0),
        (0, 0, -1), (0, 0, 1),
    )
    for z in range(nz):
        for y in range(ny):
            for x in range(nx):
                if not mask[z][y][x]:
                    continue
                for corners, (ddx, ddy, ddz) in zip(faces, neighbors):
                    neighbor = (x + ddx, y + ddy, z + ddz)
                    xx, yy, zz = neighbor
                    if (0 <= xx < nx and 0 <= yy < ny and 0 <= zz < nz
                            and mask[zz][yy][xx]):
                        continue
                    face_ids = [vertex((x + cx, y + cy, z + cz))
                                for cx, cy, cz in corners]
                    triangles.extend(((face_ids[0], face_ids[1], face_ids[2]),
                                      (face_ids[0], face_ids[2], face_ids[3])))

    surface = TriangulatedSurface(tuple(vertices), tuple(triangles))
    volume = validate_closed_surface(surface)
    _validate_vertex_manifold(surface)
    expected_volume = sum(value for plane in mask for row in plane for value in row)
    expected_volume *= dx * dy * dz
    if not math.isclose(volume, expected_volume, rel_tol=1e-10, abs_tol=1e-12):
        raise ValueError("voxel surface volume does not match retained cell volume")
    return surface

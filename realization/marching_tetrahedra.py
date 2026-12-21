"""Piecewise-linear cell-center isosurface with conforming box-face caps."""
from itertools import permutations, product
import math

from density_grid_3d import _check_grid
from extrude import TriangulatedSurface, _cross, _subtract, validate_closed_surface
from voxel_surface import _validate_vertex_manifold


def extract_subcell_surface(grid, threshold=0.5):
    """Retain density >= threshold, extending the nearest samples to the box."""
    _check_grid(grid)
    if not math.isfinite(threshold) or not 0 <= threshold <= 1:
        raise ValueError("threshold must lie in [0,1]")
    counts = grid.nx, grid.ny, grid.nz
    axes = [[o] + [o + h*(i+.5) for i in range(n)] + [o + n*h]
            for o, h, n in zip(grid.origin, grid.spacing, counts)]
    samples = [[0] + list(range(n)) + [n-1] for n in counts]
    vertices, triangles, indices = [], [], {}

    def value(p):
        i, j, k = (samples[d][p[d]] for d in range(3))
        delta = grid.density[k][j][i] - threshold
        return 1.e-7 if delta == 0 else delta

    def xyz(p):
        return tuple(axes[d][p[d]] for d in range(3))

    def vertex(a, b=None):
        # A single global ID per grid edge avoids cracks between neighboring
        # tetrahedra, including on the clipped exterior of the box.
        if b is not None and b < a:
            a, b = b, a
        key = a, b
        if key not in indices:
            point = xyz(a)
            if b is not None:
                va, vb = value(a), value(b)
                t = va / (va - vb)
                point = tuple(x + t*(y-x) for x, y in zip(point, xyz(b)))
            indices[key] = len(vertices)
            vertices.append(point)
        return indices[key]

    def emit(polygon, outward):
        for i in range(1, len(polygon)-1):
            a, b, c = polygon[0], polygon[i], polygon[i+1]
            normal = _cross(_subtract(vertices[b], vertices[a]),
                            _subtract(vertices[c], vertices[a]))
            dot = sum(x*y for x, y in zip(normal, outward))
            if not math.isfinite(dot) or dot == 0:
                raise ValueError("degenerate subcell triangle")
            triangles.append((a, b, c) if dot > 0 else (a, c, b))

    def cap(face, axis, sign):
        polygon = []
        for a, b in zip(face, face[1:] + face[:1]):
            if value(a) > 0:
                polygon.append(vertex(a))
            if (value(a) > 0) != (value(b) > 0):
                polygon.append(vertex(a, b))
        emit(polygon, tuple(sign if i == axis else 0 for i in range(3)))

    orders = tuple(permutations(range(3)))
    for origin in product(*(range(n+1) for n in counts)):
        # Cube corners are reached along each monotone path from min to max.
        corners = [tuple(origin[d] + ((bits >> d) & 1) for d in range(3))
                   for bits in range(8)]
        inside = {p for p in corners if value(p) > 0}
        if not inside:
            continue
        if len(inside) == 8 and all(0 < origin[d] < counts[d] for d in range(3)):
            continue
        for first, _, last in orders:
            tet = (origin, corners[1 << first], corners[7 ^ (1 << last)], corners[7])
            if origin[last] == 0:
                cap(tet[:3], last, -1)
            if origin[first] == counts[first]:
                cap(tet[1:], first, 1)
            high = [p for p in tet if p in inside]
            low = [p for p in tet if p not in inside]
            if not high or not low:
                continue
            outward = _subtract(xyz(low[0]), xyz(high[0]))
            if len(high) == 2:
                a, b = high
                c, d = low
                polygon = [vertex(a, c), vertex(a, d), vertex(b, d), vertex(b, c)]
            else:
                polygon = [vertex(a, b) for a in high for b in low]
            emit(polygon, outward)

    if not triangles:
        raise ValueError("no samples retained at the requested threshold")
    result = TriangulatedSurface(tuple(vertices), tuple(triangles))
    volume = validate_closed_surface(result)
    _validate_vertex_manifold(result)
    if volume > math.prod(grid.dimensions) * (1 + 1.e-10):
        raise ValueError("subcell volume exceeds domain volume")
    return result

"""Explicit voxel geometry controls with per-operation measures."""
from dataclasses import replace
import itertools
import math

from density_grid_3d import DensityGrid3D, threshold_mask
from voxel_surface import extract_voxel_surface

NEIGHBORS = ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))


def neighbors(p):
    return (tuple(a+b for a, b in zip(p, d)) for d in NEIGHBORS)


def components(cells):
    remaining = set(cells)
    result = []
    while remaining:
        part = {remaining.pop()}
        queue = list(part)
        while queue:
            for q in neighbors(queue.pop()):
                if q in remaining:
                    remaining.remove(q)
                    part.add(q)
                    queue.append(q)
        result.append(part)
    return result


def measure(cells, spacing):
    voxel_volume = math.prod(spacing)
    face_areas = [voxel_volume / step for step in spacing]
    area = 0.
    for p in cells:
        for i, q in enumerate(neighbors(p)):
            if q not in cells:
                area += face_areas[i // 2]
    return dict(volume=len(cells)*voxel_volume, surface_area=area,
                cells=len(cells), components=len(components(cells)))


def feature_check(cells, spacing, radius):
    """Report cells lost by a discrete spherical opening at the given radius."""
    if not math.isfinite(radius) or radius <= 0:
        raise ValueError("feature radius must be positive and finite")
    if radius < max(spacing):
        raise ValueError("feature radius must span at least one cell on each axis")
    bounds = [math.floor(radius / step) for step in spacing]
    if math.prod(2*n+1 for n in bounds) > 4096:
        raise ValueError("feature neighborhood exceeds 4096 offsets")
    offsets = [d for d in itertools.product(*(range(-n, n+1) for n in bounds))
               if sum((v*s)**2 for v, s in zip(d, spacing)) <= radius**2*(1+1e-12)]
    core = {p for p in cells if all(tuple(a+b for a, b in zip(p, d)) in cells for d in offsets)}
    opened = {tuple(a+b for a, b in zip(p, d)) for p in core for d in offsets}
    lost = cells - opened
    return dict(radius=radius, neighborhood_points=len(offsets),
                removed_cells=len(lost), removed_volume=len(lost)*math.prod(spacing),
                method="discrete spherical opening")


def _bounds(cells, grid):
    return [[o + h*min(p[i] for p in cells), o + h*(max(p[i] for p in cells)+1)]
            for i, (o, h) in enumerate(zip(grid.origin, grid.spacing))]


def apply_controls(grid, threshold=0.5, *, smoothing_steps=0, remove_below=0,
                   fill_holes_at_most=0, feature_radius=None, protected=(), protected_faces=()):
    if not isinstance(grid, DensityGrid3D):
        raise ValueError("expected a 3D density grid")
    if min(smoothing_steps, remove_below, fill_holes_at_most) < 0 or smoothing_steps > 20:
        raise ValueError("invalid operation counts")
    mask = threshold_mask(grid, threshold)
    cells = {(x, y, z) for z, plane in enumerate(mask)
             for y, row in enumerate(plane) for x, value in enumerate(row) if value}
    anchors = {tuple(p) for p in protected}
    exposed = set()
    for x, y, z, face in protected_faces:
        if face not in {axis+side for axis in "xyz" for side in ("_min", "_max")}:
            raise ValueError("invalid protected face")
        anchors.add((x, y, z))
        neighbor = [x, y, z]
        neighbor["xyz".index(face[0])] += 1 if face.endswith("_max") else -1
        exposed.add(tuple(neighbor))
    if cells & exposed:
        raise ValueError("protected face must be exposed in the input")
    if not anchors <= cells:
        raise ValueError("protected cells must be occupied in the input")
    domain = {(x, y, z) for z in range(grid.nz) for y in range(grid.ny) for x in range(grid.nx)}
    records = []
    result = surface = None

    def checked_geometry(candidate):
        if not candidate:
            raise ValueError("controls removed the entire solid")
        if not anchors <= candidate or candidate & exposed:
            raise ValueError("protected attachment changed")
        density = tuple(tuple(tuple(float((x, y, z) in candidate) for x in range(grid.nx))
                              for y in range(grid.ny)) for z in range(grid.nz))
        candidate_grid = replace(grid, density=density)
        return candidate_grid, extract_voxel_surface(candidate_grid, 0.5)

    def record(name, candidate):
        nonlocal cells, result, surface
        candidate |= anchors
        candidate -= exposed
        result, surface = checked_geometry(candidate)
        before, after = measure(cells, grid.spacing), measure(candidate, grid.spacing)
        records.append(dict(operation=name, before=before, after=after,
                            bounds_before=_bounds(cells, grid), bounds_after=_bounds(candidate, grid),
                            topology_validated=True, protected_faces=len(protected_faces),
                            boundary_triangles=len(surface.triangles),
                            changed_volume=len(cells ^ candidate)*math.prod(grid.spacing),
                            volume_change=after["volume"]-before["volume"],
                            area_change=after["surface_area"]-before["surface_area"]))
        cells = candidate

    for _ in range(smoothing_steps):
        record("six_neighbor_majority", {p for p in domain
               if sum(q in cells for q in neighbors(p)) + (p in cells) >= 4})
    if remove_below:
        record("remove_small_components", set().union(
            *(part for part in components(cells) if len(part) >= remove_below)))
    if fill_holes_at_most:
        holes = [part for part in components(domain-cells)
                 if len(part) <= fill_holes_at_most and
                 all(0 < x < grid.nx-1 and 0 < y < grid.ny-1 and 0 < z < grid.nz-1
                     for x, y, z in part)]
        record("fill_enclosed_holes", cells.union(*holes))
    if result is None:
        result, surface = checked_geometry(cells)
    report = dict(operations=records, final=measure(cells, grid.spacing),
                  protected_cells=len(anchors), protected_faces=len(protected_faces),
                  bounds=_bounds(cells, grid), topology_validated=True)
    if feature_radius is not None:
        report["feature_check"] = feature_check(cells, grid.spacing, feature_radius)
    return result, surface, report

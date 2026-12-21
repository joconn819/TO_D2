"""Load the fixed hole and thin-neck benchmark and check mesh topology."""
from collections import defaultdict
from dataclasses import replace
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from boundary_attachments_3d import BoundaryAttachment3D, add_voxel_boundary_attachments
from density_grid_3d import DensityGrid3D, threshold_mask
from extrude import validate_closed_surface
from voxel_surface import _validate_vertex_manifold


def fixture():
    data = json.loads((ROOT / "benchmarks/fixtures/subcell-hole-neck.json").read_text())
    plane = tuple(tuple(data["density"][c] for c in row) for row in data["rows_y_increasing"])
    counts = (len(plane[0]), len(plane), data["layers"])
    spacing = tuple(data["spacing"])
    grid = DensityGrid3D(*counts, tuple(data["origin"]), spacing,
                         tuple(n*h for n, h in zip(counts, spacing)), (plane,) * counts[2])
    return grid, data


def attach(grid, inputs, threshold):
    """Promote attached samples to full material before either extraction."""
    tags = tuple(BoundaryAttachment3D(**item) for item in inputs)
    expanded = add_voxel_boundary_attachments(grid, threshold_mask(grid, threshold), tags)
    samples = [[list(row) for row in plane] for plane in grid.density]
    for tag in expanded.attachments:
        for x, y, z in tag.cells:
            samples[z][y][x] = 1.
    return replace(grid, density=tuple(tuple(tuple(row) for row in plane) for plane in samples)), expanded


def measures(surface):
    volume = validate_closed_surface(surface)
    _validate_vertex_manifold(surface)
    links = defaultdict(set)
    for a, b, c in surface.triangles:
        links[a].update((b, c))
        links[b].update((a, c))
        links[c].update((a, b))
    remaining = set(links)
    components = 0
    while remaining:
        components += 1
        queue = [remaining.pop()]
        while queue:
            found = links[queue.pop()] & remaining
            remaining.difference_update(found)
            queue.extend(found)
    edges = sum(map(len, links.values())) // 2
    return dict(surface_components=components, vertices=len(links),
                triangles=len(surface.triangles), volume=volume,
                euler_characteristic=len(links)-edges+len(surface.triangles))

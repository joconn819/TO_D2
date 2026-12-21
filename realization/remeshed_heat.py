"""Independent P1 heat reanalysis on a triangulated planar solid profile."""
import argparse
import json
import math
from pathlib import Path


def remesh_heat(profile, record, max_area, conductivity=1., source=1.):
    import numpy as np
    import meshpy.triangle as triangle
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve

    if not all(math.isfinite(v) and v > 0 for v in (max_area, conductivity, source)):
        raise ValueError("area, conductivity and source must be positive and finite")
    if float(record["geometry"]["area"]) / max_area > 250000:
        raise ValueError("requested mesh exceeds the 250000 triangle estimate limit")
    points, facets, holes = [], [], []
    for loop in profile["loops"]:
        polygon = loop["points"]
        if len(polygon) < 4 or polygon[0] != polygon[-1]:
            raise ValueError("profile loops must be closed")
        start = len(points)
        points.extend(polygon[:-1])
        n = len(polygon)-1
        facets.extend((start+i, start+(i+1) % n) for i in range(n))
        if loop["is_hole"]:
            a, b = polygon[0], polygon[1]
            dx, dy = b[0]-a[0], b[1]-a[1]
            # Hole loops are clockwise. Move just to the right of the edge.
            holes.append(((a[0]+b[0])/2 + dy*1e-5,
                          (a[1]+b[1])/2 - dx*1e-5))
    info = triangle.MeshInfo()
    info.set_points(points)
    info.set_facets(facets)
    if holes:
        info.set_holes(holes)
    mesh = triangle.build(info, max_volume=max_area, min_angle=25)
    xy = np.asarray(mesh.points, dtype=float)
    elements = np.asarray(mesh.elements, dtype=int)
    if not len(elements):
        raise ValueError("triangulation produced no elements")
    rows, cols, values = [], [], []
    rhs = np.zeros(len(xy))
    area = 0.
    for nodes in elements:
        coords = xy[nodes]
        basis = np.column_stack((np.ones(3), coords))
        cell_area = abs(np.linalg.det(basis))/2
        if cell_area <= 0:
            raise ValueError("degenerate triangle")
        gradients = np.linalg.inv(basis)[1:, :].T
        local = conductivity * cell_area * (gradients @ gradients.T)
        rows.extend(np.repeat(nodes, 3))
        cols.extend(np.tile(nodes, 3))
        values.extend(local.ravel())
        rhs[nodes] += source*cell_area/3
        area += cell_area
    expected = float(record["geometry"]["area"])
    if not math.isclose(area, expected, rel_tol=1e-8, abs_tol=1e-12):
        raise ValueError("triangulated area differs from the realized profile")
    matrix = coo_matrix((values, (rows, cols)), shape=(len(xy), len(xy))).tocsr()
    origin = record["mesh"]["origin"]
    spacing = record["mesh"]["spacing"]
    sink = np.zeros(len(xy), dtype=bool)
    tolerance = min(spacing)*1e-7
    for attachment in profile["attachments"]:
        if attachment["kind"] != "sink" or attachment["side"] != "left":
            raise ValueError("this reanalysis supports left-side sink attachments only")
        for x, y in attachment["cells"]:
            lower, upper = origin[1]+y*spacing[1], origin[1]+(y+1)*spacing[1]
            sink |= ((abs(xy[:, 0]-origin[0]) <= tolerance) &
                     (xy[:, 1] >= lower-tolerance) & (xy[:, 1] <= upper+tolerance))
    if not sink.any():
        raise ValueError("no sink nodes found")
    free = ~sink
    temperature = np.zeros(len(xy))
    temperature[free] = spsolve(matrix[free][:, free], rhs[free])
    if not np.isfinite(temperature).all():
        raise ValueError("nonfinite solution")
    residual = matrix @ temperature-rhs
    generated = float(rhs.sum())
    sink_rate = float(-residual[sink].sum())
    report = dict(nodes=len(xy), triangles=len(elements), area=area, max_triangle_area=max_area,
                  thermal_compliance=float(rhs @ temperature),
                  maximum_temperature=float(temperature.max()), generated_heat=generated,
                  sink_heat_rate=sink_rate,
                  relative_free_residual=float(np.linalg.norm(residual[free]) /
                                               max(np.linalg.norm(rhs[free]), 1e-30)),
                  relative_heat_imbalance=abs(sink_rate-generated)/generated)
    return report, (xy, elements, temperature)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("profile", type=Path)
    p.add_argument("record", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--max-area", type=float, required=True)
    p.add_argument("--levels", type=int, default=3)
    p.add_argument("--conductivity", type=float, default=1.)
    p.add_argument("--source", type=float, default=1.)
    p.add_argument("--reference", type=Path, help="grid-solid reanalysis JSON for comparison")
    args = p.parse_args()
    if not 1 <= args.levels <= 4:
        p.error("levels must be between 1 and 4")
    args.output.mkdir(parents=True, exist_ok=False)
    profile = json.loads(args.profile.read_text())
    record = json.loads(args.record.read_text())
    import numpy as np
    reports = []
    for level in range(args.levels):
        report, (points, triangles, temperature) = remesh_heat(
            profile, record, args.max_area / 4**level, args.conductivity, args.source)
        np.savez_compressed(args.output / f"mesh-{level}.npz", points=points,
                            triangles=triangles, temperature=temperature)
        reports.append(report)
    (args.output / "report.json").write_text(json.dumps(reports, indent=2) + "\n")
    if args.reference:
        reference = json.loads(args.reference.read_text())["thermal_compliance"]
        comparison = dict(grid_solid_compliance=reference,
                          relative_gaps=[abs(r["thermal_compliance"]-reference)/abs(reference)
                                         for r in reports])
        (args.output / "comparison.json").write_text(json.dumps(comparison, indent=2) + "\n")
    print(json.dumps(reports, indent=2))


if __name__ == "__main__":
    main()

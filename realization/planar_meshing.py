"""Constrained triangular mesh of a realized planar profile."""


def triangulate_profile(profile, max_area, expected_area):
    import math
    import numpy as np
    import meshpy.triangle as triangle

    if not math.isfinite(max_area) or max_area <= 0:
        raise ValueError("maximum triangle area must be positive and finite")
    if expected_area / max_area > 250000:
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
    edges = np.asarray(mesh.facets, dtype=int)
    if not len(elements):
        raise ValueError("triangulation produced no elements")
    return xy, elements, edges

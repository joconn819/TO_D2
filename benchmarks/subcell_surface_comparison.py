#!/usr/bin/env python3
"""Compare whole-voxel and clipped marching-tetrahedra surfaces after STL replay."""
import argparse
import json
import math
from pathlib import Path

from subcell_fixture import ROOT, attach, fixture, measures
from density_grid_3d import read_vtu_density_3d
from extrude import _cross, _subtract, read_ascii_stl, write_ascii_stl
from marching_tetrahedra import extract_subcell_surface
from voxel_surface import extract_voxel_surface


def patch_area(surface, grid, tag):
    """Clip coplanar boundary triangles to the exact rectangular patch."""
    axis = "xyz".index(tag["face"][0])
    side = grid.origin[axis] + (grid.dimensions[axis] if tag["face"].endswith("max") else 0.)
    bounds = {d: tuple(grid.origin[d]+v*grid.dimensions[d]
                       for v in tag["ranges"]["xyz"[d]]) for d in range(3) if d != axis}
    area = 0.
    for face in surface.triangles:
        polygon = [surface.vertices[i] for i in face]
        if any(abs(p[axis]-side) > 1e-12 for p in polygon):
            continue
        for d, interval in bounds.items():
            for cut, sign in zip(interval, (1, -1)):
                clipped = []
                for a, b in zip(polygon, polygon[1:] + polygon[:1]):
                    keep_a = sign*(a[d]-cut) >= 0
                    if keep_a:
                        clipped.append(a)
                    if keep_a != (sign*(b[d]-cut) >= 0):
                        t = (cut-a[d])/(b[d]-a[d])
                        clipped.append(tuple(x+t*(y-x) for x, y in zip(a, b)))
                polygon = clipped
        for i in range(1, len(polygon)-1):
            area += .5 * abs(_cross(_subtract(polygon[i], polygon[0]),
                                    _subtract(polygon[i+1], polygon[0]))[axis])
    target = math.prod(hi-lo for lo, hi in bounds.values())
    if not math.isclose(area, target, rel_tol=1e-9, abs_tol=1e-12):
        raise ValueError(f"lost patch {tag['name']}: {area} vs {target}")
    return area


def compare(name, grid, data, output):
    threshold = data["threshold"]
    grid, tags = attach(grid, data["attachments"], threshold)
    results = {"attachment_added_cells": tags.added_cells, "threshold": threshold}
    for method, extract in (("voxel", extract_voxel_surface), ("subcell", extract_subcell_surface)):
        path = output / f"{name}-{method}.stl"
        surface = extract(grid, threshold)
        write_ascii_stl(surface, path)
        replay = read_ascii_stl(path)
        result = measures(replay)
        if result != measures(surface) or result["surface_components"] != 1:
            raise ValueError("surface replay or connectivity failed")
        result["surface_area"] = .5 * math.fsum(
            math.hypot(*_cross(_subtract(replay.vertices[b], replay.vertices[a]),
                               _subtract(replay.vertices[c], replay.vertices[a])))
            for a, b, c in replay.triangles)
        result["patch_areas"] = {tag["name"]: patch_area(replay, grid, tag)
                                 for tag in data["attachments"]}
        results[method] = result
    for key in ("volume", "surface_area"):
        results[key+"_relative_change"] = results["subcell"][key] / results["voxel"][key] - 1
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    grid, data = fixture()
    probe = compare("fixture", grid, data, args.output)
    expected = data["expected"]
    lower, upper = expected["subcell_volume_interval"]
    if not (lower <= probe["subcell"]["volume"] <= upper and
            probe["subcell"]["euler_characteristic"] == expected["euler_characteristic"]):
        raise ValueError("subcell fixture missed its volume or topology gate")
    name = "prismatic-cantilever-3d-24"
    inputs = json.loads((ROOT / "cases" / (name + ".json")).read_text())
    archive = ROOT / "docs/assets/data/prismatic-cantilever-20261216"
    grid = read_vtu_density_3d(archive / (name + ".vtu"))
    beam = compare("cantilever", grid, inputs["realization"], args.output)
    if (beam["attachment_added_cells"] != 76 or
            not math.isclose(beam["voxel"]["volume"], 1424 * 2 / (24*12*12), rel_tol=1e-10)):
        raise ValueError("voxel reference mismatch")
    print(json.dumps(dict(fixture=probe, cantilever=beam), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()

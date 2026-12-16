#!/usr/bin/env python3
"""Evaluate the L-bracket stress reference on uniform-density mesh ladders."""

import argparse
import json
from pathlib import Path

from l_bracket_stress_reference import LBracket


DEFAULT_MESHES = ("2d:20x20", "2d:40x40", "2d:80x80", "2d:160x160",
                  "2d:320x320", "3d:20x20x2", "3d:40x40x4", "3d:60x60x6")


def parse_mesh(value):
    kind, dimensions = value.split(":", 1)
    sizes = tuple(int(part) for part in dimensions.split("x"))
    if kind == "2d" and len(sizes) == 2:
        return sizes[0], 0
    if kind == "3d" and len(sizes) == 3 and sizes[0] == sizes[1]:
        return sizes[0], sizes[2]
    raise argparse.ArgumentTypeError(f"invalid L-bracket mesh: {value}")


def run(meshes, densities):
    records = []
    for subdivisions, depth_subdivisions in meshes:
        model = LBracket(subdivisions, depth_subdivisions)
        for density in densities:
            metrics, _, _ = model.evaluate([density] * len(model.dofs))
            records.append({
                "subdivisions": subdivisions,
                "depth_subdivisions": depth_subdivisions,
                "dimension": model.dim,
                "uniform_density": density,
                "ks_parameter": 2.0,
                **metrics,
            })
            print(json.dumps(records[-1]), flush=True)
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mesh", action="append", default=None,
                        help="mesh as 2d:NxN or 3d:NxNxNz; repeatable")
    parser.add_argument("--density", type=float, action="append", default=None,
                        help="uniform density in (0, 1]; repeatable")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    meshes = [parse_mesh(value) for value in (args.mesh or DEFAULT_MESHES)]
    densities = args.density or [1.0, 0.4]
    if any(not 0 < density <= 1 for density in densities):
        parser.error("density values must be in (0, 1]")
    records = run(meshes, densities)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(records, indent=2) + "\n")


if __name__ == "__main__":
    main()

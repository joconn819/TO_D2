#!/usr/bin/env python3
"""Transfer a saved physical L-bracket field to a structured raw start."""
import argparse
import csv
import json
from pathlib import Path

from case_config import load_case, structured_design_domain_identity


def find_file(directory, suffix):
    matches = list(directory.glob(f"*{suffix}"))
    canonical = directory / suffix.lstrip(".")
    if canonical.is_file():
        matches.append(canonical)
    if len(matches) != 1:
        raise ValueError(f"expected one {suffix} file in {directory}")
    return matches[0]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", required=True, type=Path)
    p.add_argument("--source-n", required=True, type=int)
    p.add_argument("--case", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--blend", type=float, default=1., help="weight of transferred field")
    args = p.parse_args()
    if not 0 <= args.blend <= 1:
        p.error("blend must be in [0, 1]")
    case = load_case(args.case)
    if case["benchmark"] != "l_bracket" or case["dimension"] != 2 or case["mesh"]["type"] != "gmsh":
        p.error("target must be a 2D Gmsh L-bracket")
    with find_file(args.source, ".density.csv").open() as stream:
        density = {int(r["active_cell_index"]): float(r["density"]) for r in csv.DictReader(stream)}
    with find_file(args.source, ".cell-centers.csv").open() as stream:
        centers = list(csv.DictReader(stream))
    field = {}
    for row in centers:
        i = int(row["active_cell_index"])
        xy = tuple(int(float(row[k])*args.source_n) for k in ("x_center", "y_center"))
        if xy in field:
            raise ValueError("duplicate source cell")
        field[xy] = density[i]
    n = case["mesh"]["effective_subdivisions"][0]
    if n % args.source_n:
        p.error("target must be an integer refinement of source")
    values = [args.blend*field[x*args.source_n//n, y*args.source_n//n] +
              (1-args.blend)*case["optimization"]["volume_fraction"]
              for x, y in case["mesh"]["active_cells_xy"]]
    identity, count, order = structured_design_domain_identity(case, args.case)
    if len(values) != count:
        raise ValueError("target design count mismatch")
    document = dict(schema_version=1, dimension=2,
                    effective_subdivisions=case["mesh"]["effective_subdivisions"][:2],
                    design_order=order, design_domain_identity=identity, values=values)
    args.output.write_text(json.dumps(document, indent=2)+"\n")


if __name__ == "__main__":
    main()

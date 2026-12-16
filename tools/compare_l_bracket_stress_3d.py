#!/usr/bin/env python3
"""Audit and conservatively compare two uniform true-notch L-bracket fields."""

import argparse
import csv
import itertools
import json
import math
from pathlib import Path


def read_density(path, n, nz):
    cells = {}
    with Path(path).open(newline="") as stream:
        for row in csv.DictReader(stream):
            xyz = [float(row[k]) for k in ("x", "y", "z")]
            shape = (n, n, nz)
            lengths = (1., 1., .2)
            indices = tuple(round(x * m / length - .5)
                            for x, m, length in zip(xyz, shape, lengths))
            if any(i < 0 or i >= m or abs(x - (i + .5) * length / m) > 1e-10
                   for x, i, m, length in zip(xyz, indices, shape, lengths)):
                raise ValueError("density coordinate is off the expected grid")
            i, j, _ = indices
            if (i >= 2*n//5 and j >= 2*n//5) or indices in cells:
                raise ValueError("duplicate or notch cell")
            value = float(row["density"])
            if not math.isfinite(value) or not .001 - 1e-10 <= value <= 1 + 1e-10:
                raise ValueError("invalid density")
            cells[indices] = value
    if len(cells) != n*n*nz*16//25:
        raise ValueError("incomplete density field")
    return cells


def overlaps(i, coarse, fine):
    # Integer endpoints avoid roundoff at aligned boundaries.
    return [(j, (min((i+1)*fine, (j+1)*coarse) -
                  max(i*fine, j*coarse)) / fine)
            for j in range(i*fine//coarse, ((i+1)*fine+coarse-1)//coarse)]


def compare(coarse, fine, coarse_shape, fine_shape):
    errors = []
    agreement = coarse_solid = fine_solid = 0
    weights = [[overlaps(i, c, f) for i in range(c)]
               for c, f in zip(coarse_shape, fine_shape)]
    for index, value in coarse.items():
        terms = []
        for neighbors in itertools.product(*(weights[d][i] for d, i in enumerate(index))):
            key = tuple(item[0] for item in neighbors)
            weight = math.prod(item[1] for item in neighbors)
            terms.append(weight * fine[key])
        restricted = math.fsum(terms)
        errors.append(abs(value - restricted))
        a, b = value >= .5, restricted >= .5
        agreement += a == b
        coarse_solid += a
        fine_solid += b
    return {"mean_absolute_density_difference": math.fsum(errors)/len(errors),
            "maximum_absolute_density_difference": max(errors),
            "threshold_0_5_agreement_fraction": agreement/len(errors),
            "coarse_threshold_solid_cells": coarse_solid,
            "transferred_fine_threshold_solid_cells": fine_solid}


def audit_history(path, bound, scale):
    with Path(path).open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows or [int(r["iteration"]) for r in rows] != list(range(len(rows))):
        raise ValueError("invalid iteration sequence")
    data = [{k: float(v) for k, v in row.items()} for row in rows]
    if any(not math.isfinite(v) for row in data for v in row.values()):
        raise ValueError("nonfinite history")
    volume = max(r["volume_fraction"] for r in data)
    stress = max((r["ks_von_mises_stress"]-bound)/scale for r in data)
    residual = max(r["relative_residual"] for r in data)
    if volume > .4 + 1e-9 or stress > 1e-6 + 1e-12 or residual > 1e-8:
        raise ValueError("history violates feasibility or residual gate")
    return {"rows": len(rows), "maximum_volume": volume,
            "maximum_normalized_stress_residual": stress,
            "maximum_state_residual": residual, "final": data[-1]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for side in ("coarse", "fine"):
        parser.add_argument("--" + side + "-density", required=True)
        parser.add_argument("--" + side + "-history", required=True)
        parser.add_argument("--" + side + "-shape", required=True, nargs=2, type=int,
                            metavar=("N", "NZ"))
    parser.add_argument("--bound", type=float, default=174.23948949152148)
    parser.add_argument("--scale", type=float, default=145.1995745762679)
    args = parser.parse_args()
    fields, histories, shapes = [], [], []
    for side in ("coarse", "fine"):
        n, nz = getattr(args, side + "_shape")
        if n <= 0 or n % 5 or nz <= 0:
            parser.error("N must be a positive multiple of five and NZ positive")
        shapes.append((n, n, nz))
        fields.append(read_density(getattr(args, side + "_density"), n, nz))
        histories.append(audit_history(getattr(args, side + "_history"),
                                       args.bound, args.scale))
    print(json.dumps({"coarse_history": histories[0], "fine_history": histories[1],
                      "comparison": compare(*fields, *shapes),
                      "transfer": "volume overlap average",
                      "convergence_claim": False}, indent=2))


if __name__ == "__main__":
    main()

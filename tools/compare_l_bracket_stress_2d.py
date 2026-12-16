#!/usr/bin/env python3
"""Audit and restrict imported L-bracket density fields using cell centers."""

import argparse
import csv
import itertools
import json
import math
from pathlib import Path

from compare_l_bracket_stress_3d import overlaps


def read_field(directory, n):
    def rows(name):
        with (directory / name).open(newline="") as stream:
            return list(csv.DictReader(stream))

    centers = rows("cell-centers.csv")
    densities = rows("density.csv")
    values = {int(r["active_cell_index"]): float(r["density"]) for r in densities}
    if len(values) != len(densities) or len(centers) != len(values):
        raise ValueError("duplicate or missing active cells")
    field = {}
    for row in centers:
        index = int(row["active_cell_index"])
        x, y = (float(row[k]) for k in ("x_center", "y_center"))
        i, j = round(x*n-.5), round(y*n-.5)
        if (not 0 <= i < n or not 0 <= j < n or
                abs(x-(i+.5)/n) > 1e-10 or abs(y-(j+.5)/n) > 1e-10 or
                (i >= 2*n//5 and j >= 2*n//5) or (i, j) in field):
            raise ValueError("invalid cell center")
        value = values[index]
        if not math.isfinite(value) or not .001-1e-10 <= value <= 1+1e-10:
            raise ValueError("invalid density")
        field[i, j] = value
    if len(field) != n*n*16//25:
        raise ValueError("incomplete active domain")
    return field


def audit_history(directory):
    with (directory / "history.csv").open(newline="") as stream:
        rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)]
    if not rows or any(not math.isfinite(v) for row in rows for v in row.values()):
        raise ValueError("invalid history")
    if [r["iteration"] for r in rows] != list(range(len(rows))):
        raise ValueError("invalid iteration sequence")
    volume = max(r["volume_fraction"] for r in rows)
    stress = max((r["ks_von_mises_stress"]-32.71891177986164)/27.26575981655137
                 for r in rows)
    residual = max(r["relative_solve_residual"] for r in rows)
    if volume > .4+1e-9 or stress > 1e-6+1e-12 or residual > 1e-8:
        raise ValueError("history violates feasibility or residual gate")
    return {"rows": len(rows), "maximum_volume": volume,
            "maximum_normalized_stress_residual": stress,
            "maximum_state_residual": residual, "final": rows[-1]}


def compare(coarse, fine, nc, nf):
    weights = [overlaps(i, nc, nf) for i in range(nc)]
    errors = []
    agreement = a_count = b_count = 0
    for (i, j), value in coarse.items():
        restricted = math.fsum(wi*wj*fine[ii, jj]
                               for (ii, wi), (jj, wj) in
                               itertools.product(weights[i], weights[j]))
        errors.append(abs(value-restricted))
        a, b = value >= .5, restricted >= .5
        agreement += a == b
        a_count += a
        b_count += b
    return {"mean_absolute_density_difference": math.fsum(errors)/len(errors),
            "maximum_absolute_density_difference": max(errors),
            "threshold_0_5_agreement_fraction": agreement/len(errors),
            "coarse_threshold_solid_cells": a_count,
            "transferred_fine_threshold_solid_cells": b_count}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for side in ("coarse", "fine"):
        parser.add_argument("--"+side, type=Path, required=True)
        parser.add_argument("--"+side+"-n", type=int, required=True)
    args = parser.parse_args()
    if any(n <= 0 or n % 5 for n in (args.coarse_n, args.fine_n)):
        parser.error("grid sizes must be positive multiples of five")
    a, b = read_field(args.coarse, args.coarse_n), read_field(args.fine, args.fine_n)
    print(json.dumps({"coarse_history": audit_history(args.coarse),
                      "fine_history": audit_history(args.fine),
                      "comparison": compare(a, b, args.coarse_n, args.fine_n),
                      "transfer": "volume overlap average",
                      "convergence_claim": False}, indent=2))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Measure a zero-exterior density filter on the L-bracket lattice.

This is an explicit padding convention for sensitivity study. It does not
establish the padding convention used by the published optimization.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.sparse import diags
from scipy.spatial import cKDTree



def zero_exterior_filter(p, n):
    centers = (p.model.origins+.5)/n
    radius = .015
    reach = int(np.ceil(radius*n))
    offsets = np.array([(i, j) for i in range(-reach, reach+1)
                        for j in range(-reach, reach+1)])
    full_weight = np.maximum(0., radius-np.linalg.norm(offsets/n, axis=1)).sum()
    neighbors = cKDTree(centers).query_ball_point(centers, radius)
    active_weight = np.array([np.maximum(0., radius-np.linalg.norm(centers[ids]-centers[i], axis=1)).sum()
                              for i, ids in enumerate(neighbors)])
    padded = diags(active_weight/full_weight) @ p.filter
    ones = np.ones(p.ns)
    row_sums = padded @ ones
    interior = abs(active_weight-full_weight) < 1e-12*full_weight
    if np.any(row_sums > 1.+1e-12) or np.any(row_sums <= 0.) or not np.any(interior):
        raise ValueError("invalid padded filter")
    return padded, row_sums, interior


def run(n):
    from rutsch_separate_volume_reference import SeparateReference
    ref = SeparateReference(n, .003)
    p = ref.p
    padded, row_sums, interior = zero_exterior_filter(p, n)
    index = np.arange(p.ns)
    x = .65+.04*np.sin(.31*index)
    direction = np.cos(.37*index)
    active_values, _, active_metrics = ref.evaluate(x)
    p.filter = padded
    ref.cached_x = None
    values, gradients, metrics = ref.evaluate(x)
    step = 1e-5
    plus = ref.evaluate(x+step*direction)[0]
    minus = ref.evaluate(x-step*direction)[0]
    fd = (plus-minus)/(2*step)
    error = np.max(abs(fd-gradients @ direction)/np.maximum(1., abs(fd)))
    a, b = np.sin(index*.17), np.cos(index*.23)
    adjoint_error = abs(a @ (padded @ b)-(padded.T @ a) @ b)
    if error > 2e-5 or adjoint_error > 1e-9:
        raise ValueError(f"padding derivative check failed: {error}, {adjoint_error}")
    return dict(grid=n, active_cells=p.ns, interior_cells=int(interior.sum()),
                minimum_row_sum=float(row_sums.min()), maximum_row_sum=float(row_sums.max()),
                filter_adjoint_error=float(adjoint_error), directional_relative_error=float(error),
                active_normalized_metrics=active_metrics, zero_padded_metrics=metrics,
                active_values=active_values.tolist(), padded_values=values.tolist(),
                convention="zero exterior on the cell-center lattice")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", type=int, choices=(20, 40, 80, 160), required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.grid), indent=2, allow_nan=False)+"\n")

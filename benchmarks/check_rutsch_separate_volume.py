#!/usr/bin/env python3
"""Independently reassemble the two load states of a bracket pilot."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.special import logsumexp
from scipy.spatial import cKDTree

from l_bracket_stress_reference import LBracket, element_operators, von_mises


def check(path):
    result = json.loads(path.read_text())
    grid = result["grid"]
    depth = grid[2] if isinstance(grid, list) else 0
    n = grid[0] if depth else grid
    if n not in (20, 40) or (depth and grid != [20, 20, 2]) or result["stress_case"] != "vertical" or result["displacement_case"] != "horizontal":
        raise ValueError("incompatible pilot")
    floor = result.get("stiffness_floor", 1e-6)
    padding = result.get("padding", "active")
    if floor not in (0., 1e-6) or padding not in ("active", "zero_exterior") or (depth and padding != "active"):
        raise ValueError("unsupported stiffness or padding")
    model = LBracket(n, depth)
    x = np.asarray(result["design"])
    if x.shape != (len(model.dofs),) or np.any(~np.isfinite(x)) or np.any(x < 1e-9-1e-12) or np.any(x > 1+1e-12):
        raise ValueError("invalid design")
    spacing = np.array([1/n, 1/n, .2/depth] if depth else [1/n, 1/n])
    centers = (model.origins+.5)*spacing
    neighbors = cKDTree(centers).query_ball_point(centers, .015)
    reach = int(np.ceil(.015*n))
    full_weight = sum(max(0., .015-np.hypot(i/n, j/n))
                      for i in range(-reach, reach+1) for j in range(-reach, reach+1))
    z = np.empty_like(x)
    for i, ids in enumerate(neighbors):
        weights = np.maximum(0., .015-np.linalg.norm(centers[ids]-centers[i], axis=1))
        z[i] = weights @ x[ids]/(full_weight if padding == "zero_exterior" else weights.sum())
    rho = 1e-9+(1.-1e-9)*(np.tanh(2.5)+np.tanh(5*(z-.5)))/(2*np.tanh(2.5))
    _, _, b, d, ke = element_operators(spacing, .3)
    matrix = coo_matrix(((1e5*(floor+(1.-floor)*rho**3)[:, None, None]*ke).ravel(),
                         (model.rows, model.cols)), shape=(model.size,)*2).tocsr()
    fx = np.zeros_like(model.force)
    fx[0::model.dim] = model.force[1::model.dim]
    states, residuals = [], []
    for force in (model.force, fx):
        u = np.zeros(model.size)
        u[model.free] = spsolve(matrix[model.free][:, model.free], force[model.free])
        states.append(u)
        residuals.append(np.linalg.norm((matrix @ u-force)[model.free])/np.linalg.norm(force[model.free]))
    polygon = np.array([(0., 0.), (1., 0.), (1., .4), (.4, .4), (.4, 1.), (0., 1.)])
    distances = []
    for a, end in zip(polygon, np.roll(polygon, -1, axis=0), strict=True):
        edge = end-a
        t = np.clip((centers[:, :2]-a) @ edge/(edge @ edge), 0., 1.)
        distances.append(np.linalg.norm(centers[:, :2]-a-t[:, None]*edge, axis=1))
    if depth:
        distances.extend((centers[:, 2], .2-centers[:, 2]))
    selected = np.min(distances, axis=0) >= .015
    stress = np.einsum("ab,bi,ci->ca", 1e5*d, b.mean(axis=0), states[0][model.dofs])
    vm, _ = von_mises(stress)
    stress_limit = result.get("stress_limit", 70.)
    if not np.isfinite(stress_limit) or stress_limit <= 0:
        raise ValueError("invalid stress limit")
    gs = (rho/(.2+.8*rho)*vm/stress_limit-1.)[selected]
    nodes = np.setdiff1d(np.arange(0, model.size, model.dim), model.fixed)
    limit = result["displacement_limit"]
    if not np.isfinite(limit) or limit <= 0:
        raise ValueError("invalid displacement limit")
    gd = np.r_[states[1][nodes]/limit-1., -states[1][nodes]/limit-1.]
    metrics = dict(volume=float(rho.mean()), stress_utilization=float(gs.max()+1),
                   displacement_utilization=float(gd.max()+1),
                   stress_ks_residual=float(logsumexp(40*gs)/40),
                   displacement_ks_residual=float(logsumexp(40*gd)/40))
    difference = max(abs(metrics[key]-result[key]) for key in metrics)
    if difference > 1e-8 or max(residuals) > 1e-8:
        raise ValueError(f"independent reassembly failed: {difference}, {residuals}")
    return dict(grid=grid, independent_states=2, maximum_metric_difference=float(difference),
                maximum_relative_state_residual=float(max(residuals)),
                ks_feasible=bool(max(metrics["stress_ks_residual"], metrics["displacement_ks_residual"]) <= 1e-9),
                **metrics)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("result", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(check(args.result), indent=2, allow_nan=False)+"\n")

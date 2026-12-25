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
    n = result["grid"]
    if n not in (20, 40) or result["stress_case"] != "vertical" or result["displacement_case"] != "horizontal":
        raise ValueError("incompatible pilot")
    model = LBracket(n)
    x = np.asarray(result["design"])
    if x.shape != (len(model.dofs),) or np.any(~np.isfinite(x)) or np.any(x < 1e-9-1e-12) or np.any(x > 1+1e-12):
        raise ValueError("invalid design")
    centers = (model.origins+.5)/n
    neighbors = cKDTree(centers).query_ball_point(centers, .015)
    z = np.empty_like(x)
    for i, ids in enumerate(neighbors):
        weights = np.maximum(0., .015-np.linalg.norm(centers[ids]-centers[i], axis=1))
        z[i] = weights @ x[ids]/weights.sum()
    rho = 1e-9+(1.-1e-9)*(np.tanh(2.5)+np.tanh(5*(z-.5)))/(2*np.tanh(2.5))
    _, _, b, d, ke = element_operators((1/n, 1/n), .3)
    matrix = coo_matrix(((1e5*(1e-6+(1.-1e-6)*rho**3)[:, None, None]*ke).ravel(),
                         (model.rows, model.cols)), shape=(model.size,)*2).tocsr()
    fx = np.zeros_like(model.force)
    fx[0::2] = model.force[1::2]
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
        t = np.clip((centers-a) @ edge/(edge @ edge), 0., 1.)
        distances.append(np.linalg.norm(centers-a-t[:, None]*edge, axis=1))
    selected = np.min(distances, axis=0) >= .015
    stress = np.einsum("ab,bi,ci->ca", 1e5*d, b.mean(axis=0), states[0][model.dofs])
    vm, _ = von_mises(stress)
    gs = (rho/(.2+.8*rho)*vm/70.-1.)[selected]
    nodes = np.setdiff1d(np.arange(0, model.size, 2), model.fixed)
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
    return dict(grid=n, independent_states=2, maximum_metric_difference=float(difference),
                maximum_relative_state_residual=float(max(residuals)),
                ks_feasible=bool(max(metrics["stress_ks_residual"], metrics["displacement_ks_residual"]) <= 1e-9),
                **metrics)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("result", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(check(args.result), indent=2, allow_nan=False)+"\n")

#!/usr/bin/env python3
"""Test a bounded uniform SQP fallback after a short adaptive warm start."""
import argparse
import json
from pathlib import Path
import tempfile

import numpy as np
from scipy.optimize import minimize

from adaptive_optimized_ladder import native
from adaptive_projected_lbfgs import project


def study(executable, directory, dim, elastic):
    physics = "elasticity" if elastic else "heat"
    n = 4 if dim == 3 else 8
    nx, ny = (2*n, n) if elastic and dim == 2 else (n, n)
    count = nx*ny*(n if dim == 3 else 1)
    mesh = dict(nx=nx, ny=ny, width=2. if elastic else 1., height=1.,
                roles=[0]*count, filter_radius=.38)
    if dim == 3:
        mesh.update(nz=n, depth=1.)
    material = (dict(young_modulus=1., void_modulus=.001, poisson_ratio=.3,
                     vertical_traction=-1.) if elastic else
                dict(conductivity=1., void_conductivity=.001, source=1.))
    evaluations = 0
    def evaluate(x, policy, parents=None):
        nonlocal evaluations
        cost = 2 if policy == "adaptive_patch" else 1
        if evaluations+cost > 240:
            raise RuntimeError("state evaluation budget")
        request = dict(mesh, **material, design=x.tolist(), policy=policy)
        if parents is not None:
            request["fixed_parents"] = parents
        result = native(executable, request, physics, directory)
        evaluations += cost
        return result
    x = np.full(count, .4)
    state = evaluate(x, "adaptive_patch")
    parents = state["selected_parents"]
    weights = np.asarray(state["volume_gradient"])
    scale = state["compliance"]
    history = []
    alpha = 1.
    for _ in range(10):
        g = np.asarray(state["gradient"])/scale
        for _ in range(20):
            trial = project(x-alpha*g, weights, .4)
            d = trial-x
            slope = float(g @ d)
            candidate = evaluate(trial, "fixed_patch", parents)
            if candidate["compliance"]/scale <= state["compliance"]/scale+1e-4*slope:
                curvature = float(d @ (np.asarray(candidate["gradient"])/scale-g))
                alpha = float(np.clip((d @ d)/curvature, 1e-4, 1e5)) if curvature > 0 else 1.
                x, state = trial, candidate
                break
            alpha *= .5
        else:
            break
        history.append(dict(policy="fixed_patch", compliance=state["compliance"]))
    best_x, best_value = x.copy(), np.inf
    cache_x, cache_state = None, None
    def objective(y):
        nonlocal cache_x, cache_state, best_x, best_value
        if cache_x is None or not np.array_equal(y, cache_x):
            if evaluations >= 239:
                raise RuntimeError("state evaluation budget")
            cache_state = evaluate(y, "uniform")
            cache_x = y.copy()
            if abs(float(weights @ y)-.4) <= 1e-8 and cache_state["compliance"] < best_value:
                best_x, best_value = y.copy(), cache_state["compliance"]
            history.append(dict(policy="uniform", compliance=cache_state["compliance"]))
        return cache_state["compliance"]/scale, np.asarray(cache_state["gradient"])/scale
    reason = "sqp_stop"
    try:
        fit = minimize(objective, x, jac=True, method="SLSQP",
                       bounds=[(.001, 1.)]*count,
                       constraints=[dict(type="eq", fun=lambda y: float(weights @ y)-.4,
                                         jac=lambda y: weights)],
                       options=dict(maxiter=120, ftol=1e-12))
        message = str(fit.message)
        if not fit.success:
            reason = "iteration_limit" if fit.status == 9 else "sqp_failure"
    except RuntimeError as error:
        if str(error) != "state evaluation budget":
            raise
        reason, message = "evaluation_limit", str(error)
    if not np.isfinite(best_value):
        raise ValueError("no feasible uniform iterate")
    uniform = evaluate(best_x, "uniform")
    residual = float(np.max(abs(best_x-project(best_x-np.asarray(uniform["gradient"])/scale,
                                                 weights, .4))))
    if residual <= 1e-4:
        reason = "uniform_stationary"
    return dict(physics=physics, dimension=dim, stop_reason=reason, evaluations=evaluations,
                solver_message=message, initial_compliance=scale, uniform_compliance=uniform["compliance"],
                uniform_projected_residual=residual, design=best_x.tolist(), history=history)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temporary:
        results = {}
        for dim, elastic in ((2, True), (3, False)):
            key = f"{'elasticity' if elastic else 'heat'}-{dim}d"
            results[key] = study(args.executable.resolve(), Path(temporary), dim, elastic)
            print(key, results[key]["stop_reason"], results[key]["evaluations"], flush=True)
    args.output.write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")

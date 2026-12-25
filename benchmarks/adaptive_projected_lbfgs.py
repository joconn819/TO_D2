#!/usr/bin/env python3
"""Optimize frozen adaptive meshes with a projected L-BFGS-B subproblem."""
import argparse
import json
from pathlib import Path
import tempfile

import numpy as np
from scipy.optimize import minimize

from adaptive_optimized_ladder import native
from adaptive_sqp_reference import projected_residual


def project(y, weights, target):
    """Euclidean projection onto a box and a weighted volume equality."""
    w = np.asarray(weights)
    if np.any(w <= 0) or target <= .001*sum(w) or target >= sum(w):
        raise ValueError("invalid volume projection")
    clip = lambda mu: np.clip(y-mu*w, .001, 1.)
    lo, hi = -1., 1.
    while w @ clip(lo) < target:
        lo *= 2
    while w @ clip(hi) > target:
        hi *= 2
    for _ in range(70):
        mid = (lo+hi)/2
        if w @ clip(mid) > target:
            lo = mid
        else:
            hi = mid
    return clip((lo+hi)/2)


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

    def evaluate(x, parents=None):
        request = dict(mesh, **material, design=list(x),
                       policy="fixed_patch" if parents is not None else "adaptive_patch")
        if parents is not None:
            request["fixed_parents"] = parents
        return native(executable, request, physics, directory)

    x = np.full(count, .4)
    initial = evaluate(x)
    parents = initial["selected_parents"]
    weights = np.asarray(initial["volume_gradient"])
    scale = initial["compliance"]
    evaluations, stages, reason = 1, [], "stage_limit"
    for stage in range(4):
        cache_y, cache_value = None, None

        def objective(y):
            nonlocal evaluations, cache_y, cache_value
            if cache_y is not None and np.array_equal(y, cache_y):
                return cache_value
            if evaluations >= 240:
                raise RuntimeError("state_evaluation_limit")
            z = project(y, weights, .4)
            state = evaluate(z, parents)
            evaluations += 1
            gradient = np.asarray(state["gradient"])/scale
            free = (z > .001+1e-10) & (z < 1.-1e-10)
            w = weights[free]
            derivative = np.zeros(count)
            if len(w):
                derivative[free] = gradient[free] - w*(w @ gradient[free])/(w @ w)
            cache_y = y.copy()
            cache_value = (state["compliance"]/scale, derivative)
            return cache_value

        # Check the projection chain rule away from active-set transitions.
        y = x.copy()
        probe = np.sin(np.arange(count)*1.3)
        value, grad = objective(y)
        eps = 1e-6
        fd = (objective(y+eps*probe)[0]-objective(y-eps*probe)[0])/(2*eps)
        if abs(fd-grad @ probe) > 2e-5*max(1., abs(fd)):
            raise ValueError("projected gradient check failed")
        try:
            result = minimize(objective, y, jac=True, method="L-BFGS-B",
                              bounds=[(.001, 1.)]*count,
                              options=dict(maxiter=120, maxfun=180, ftol=1e-13, gtol=1e-8))
        except RuntimeError as error:
            if str(error) != "state_evaluation_limit":
                raise
            reason = str(error)
            break
        candidate_x = project(result.x, weights, .4)
        candidate = evaluate(candidate_x, parents)
        evaluations += 1
        if candidate["volume"] > .4+1e-8 or candidate["compliance"] > value*scale*(1+1e-8):
            reason = "subproblem_rejected"
            break
        x = candidate_x
        residual = projected_residual(x, np.asarray(candidate["gradient"])/scale, weights, .4)
        if evaluations >= 240:
            reason = "state_evaluation_limit"
            break
        proposed = evaluate(x)
        evaluations += 1
        accept = (set(proposed["selected_parents"]) != set(parents) and
                  proposed["compliance"] <= candidate["compliance"]*(1+1e-12))
        stages.append(dict(stage=stage, solver_success=bool(result.success),
                           solver_message=str(result.message), iterations=int(result.nit),
                           compliance=candidate["compliance"], volume=candidate["volume"],
                           projected_residual=residual, parents=parents,
                           proposed_compliance=proposed["compliance"], reselected=accept))
        if not accept:
            reason = ("frozen_stationary" if residual <= 1e-3 else "frozen_subproblem_unqualified")
            break
        parents = proposed["selected_parents"]
    return dict(physics=physics, dimension=dim, stop_reason=reason, evaluations=evaluations,
                initial_compliance=scale, design=x.tolist(), stages=stages)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temporary:
        results = {}
        for dim in (2, 3):
            for elastic in (False, True):
                key = f"{'elasticity' if elastic else 'heat'}-{dim}d"
                results[key] = study(args.executable.resolve(), Path(temporary), dim, elastic)
                print(key, results[key]["stop_reason"], results[key]["evaluations"], flush=True)
    args.output.write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")

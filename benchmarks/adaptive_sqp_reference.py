#!/usr/bin/env python3
"""Bounded constrained optimization on frozen adaptive meshes with guarded reselection."""
import argparse
import json
from pathlib import Path
import tempfile

import numpy as np
from scipy.optimize import minimize

from adaptive_optimized_ladder import native


def projected_residual(x, gradient, weights, target):
    """Infinity norm of a unit projected gradient step on the volume half-space."""
    g = np.asarray(gradient)
    scale = max(1e-30, float(np.max(np.abs(g))))
    trial = x-g/scale
    weights = np.asarray(weights)
    if np.any(weights <= 0):
        raise ValueError("positive volume derivatives required")
    clipped = lambda mu: np.clip(trial-mu*weights, .001, 1.)
    if weights @ clipped(0.) <= target:
        projected = clipped(0.)
    else:
        lo, hi = 0., 1.
        while weights @ clipped(hi) > target:
            hi *= 2
            if hi > 1e20:
                raise ValueError("volume projection failed")
        for _ in range(80):
            mid = (lo+hi)/2
            if weights @ clipped(mid) > target:
                lo = mid
            else:
                hi = mid
        projected = clipped(hi)
    return float(np.max(np.abs(x-projected)))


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
    scale = initial["compliance"]
    evaluations = 1
    stages = []
    reason = "stage_limit"
    for stage in range(4):
        cache_x, cache_state = None, None

        def state(y):
            nonlocal cache_x, cache_state, evaluations
            if cache_x is None or not np.array_equal(y, cache_x):
                if evaluations >= 240:
                    raise RuntimeError("state_evaluation_limit")
                cache_state = evaluate(y, parents)
                cache_x = y.copy()
                evaluations += 1
            return cache_state

        start = state(x)["compliance"]
        try:
            result = minimize(
                lambda y: state(y)["compliance"]/scale, x,
                jac=lambda y: np.asarray(state(y)["gradient"])/scale,
                bounds=[(.001, 1.)]*count, method="SLSQP",
                constraints=[dict(type="ineq", fun=lambda y: .4-state(y)["volume"],
                                  jac=lambda y: -np.asarray(state(y)["volume_gradient"]))],
                options=dict(ftol=1e-9, maxiter=80))
        except RuntimeError as error:
            if str(error) != "state_evaluation_limit":
                raise
            reason = str(error)
            break
        candidate = state(result.x)
        if candidate["volume"] > .4+1e-7 or candidate["compliance"] > start*(1+1e-8):
            reason = "subproblem_rejected"
            break
        x = result.x.copy()
        residual = projected_residual(x, np.asarray(candidate["gradient"])/scale,
                                      candidate["volume_gradient"], .4)
        if evaluations >= 240:
            reason = "state_evaluation_limit"
            break
        proposed = evaluate(x)
        evaluations += 1
        different = set(proposed["selected_parents"]) != set(parents)
        accept = different and proposed["compliance"] <= candidate["compliance"]*(1+1e-12)
        stages.append(dict(stage=stage, solver_success=bool(result.success),
                           solver_message=str(result.message), iterations=int(result.nit),
                           compliance=candidate["compliance"], volume=candidate["volume"],
                           projected_residual=residual, parents=parents,
                           proposed_compliance=proposed["compliance"], reselected=accept))
        if not accept:
            reason = ("frozen_stationary" if result.success and residual <= 1e-3
                      else "frozen_subproblem_unqualified")
            break
        parents = proposed["selected_parents"]
    return dict(dimension=dim, physics=physics, stop_reason=reason,
                evaluations=evaluations, initial_compliance=scale, design=x.tolist(),
                stages=stages)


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

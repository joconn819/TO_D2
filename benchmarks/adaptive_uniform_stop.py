#!/usr/bin/env python3
"""Screen a uniform-reference stop for projected adaptive optimization."""
import argparse
import json
from pathlib import Path
import tempfile

import numpy as np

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
    initial = evaluate(x, "adaptive_patch")
    parents = initial["selected_parents"]
    weights = np.asarray(initial["volume_gradient"])
    scale = initial["compliance"]
    state, policy = initial, "fixed_patch"
    alpha, history, switches = 1., [], 0
    reason = "evaluation_limit"
    while evaluations < 239:
        gradient = np.asarray(state["gradient"])/scale
        residual = float(np.max(abs(x-project(x-gradient, weights, .4))))
        history.append(dict(compliance=state["compliance"], residual=residual, policy=policy))
        if abs(state["volume"]-.4) > 1e-8:
            raise ValueError("volume gate failed")
        if residual <= 1e-4:
            if policy == "uniform":
                reason = "uniform_stationary"
                break
            reference = evaluate(x, "uniform")
            uniform_gradient = np.asarray(reference["gradient"])/scale
            uniform_residual = float(np.max(abs(x-project(x-uniform_gradient, weights, .4))))
            history[-1]["uniform_residual"] = uniform_residual
            if uniform_residual <= 1e-4:
                state, policy = reference, "uniform"
                reason = "uniform_stationary"
                break
            # The uniform space contains the selected patch space. Continue
            # on that space when frozen stationarity gives a false stop.
            state, policy, alpha = reference, "uniform", 1.
            switches += 1
            continue
        accepted = False
        for _ in range(20):
            if evaluations >= 239:
                break
            trial = project(x-alpha*gradient, weights, .4)
            direction = trial-x
            slope = float(gradient @ direction)
            if slope >= 0:
                break
            candidate = evaluate(trial, policy, parents if policy == "fixed_patch" else None)
            if candidate["compliance"]/scale <= state["compliance"]/scale + 1e-4*slope:
                curvature = float(direction @ (np.asarray(candidate["gradient"])/scale-gradient))
                alpha = float(np.clip((direction @ direction)/curvature, 1e-4, 1e5)) if curvature > 0 else 1.
                x, state, accepted = trial, candidate, True
                break
            alpha *= .5
        if not accepted:
            reason = "evaluation_limit" if evaluations >= 239 else "line_search_limit"
            break
    uniform = evaluate(x, "uniform")
    residual = float(np.max(abs(x-project(x-np.asarray(uniform["gradient"])/scale, weights, .4))))
    if reason == "uniform_stationary" and residual > 1e-4+1e-10:
        raise ValueError("uniform stationarity gate failed")
    return dict(physics=physics, dimension=dim, stop_reason=reason, evaluations=evaluations,
                switches=switches, final_policy=policy, initial_compliance=scale,
                uniform_compliance=uniform["compliance"], uniform_projected_residual=residual,
                design=x.tolist(), history=history)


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

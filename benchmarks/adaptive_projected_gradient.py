#!/usr/bin/env python3
"""Projected spectral gradient optimization on guarded frozen adaptive meshes."""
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
    evaluations, history, reason = 1, [], "evaluation_limit"
    state = evaluate(x, parents)
    evaluations += 1
    alpha = 1.
    while evaluations < 240:
        g = np.asarray(state["gradient"])/scale
        residual = float(np.max(np.abs(x-project(x-g, weights, .4))))
        row = dict(compliance=state["compliance"], volume=state["volume"],
                   projected_residual=residual, parents=parents)
        history.append(row)
        if abs(state["volume"]-.4) > 1e-8:
            raise ValueError("volume gate failed")
        if residual <= 1e-4:
            proposed = evaluate(x)
            evaluations += 1
            if (set(proposed["selected_parents"]) != set(parents) and
                    proposed["compliance"] < state["compliance"]*(1-1e-12)):
                parents = proposed["selected_parents"]
                state = proposed
                alpha = 1.
                row["reselected"] = True
                continue
            reason = "frozen_stationary"
            break
        accepted = False
        for backtrack in range(20):
            if evaluations >= 240:
                break
            trial = project(x-alpha*g, weights, .4)
            direction = trial-x
            slope = float(g @ direction)
            if slope >= 0:
                raise ValueError("projected direction is not descending")
            candidate = evaluate(trial, parents)
            evaluations += 1
            if candidate["compliance"]/scale <= state["compliance"]/scale + 1e-4*slope:
                dg = np.asarray(candidate["gradient"])/scale-g
                curvature = float(direction @ dg)
                alpha = float(np.clip((direction @ direction)/curvature, 1e-4, 1e5)) if curvature > 0 else 1.
                x, state = trial, candidate
                row["backtracks"] = backtrack
                accepted = True
                break
            alpha *= .5
        if not accepted:
            reason = "evaluation_limit" if evaluations >= 240 else "line_search_limit"
            break
    return dict(physics=physics, dimension=dim, stop_reason=reason, evaluations=evaluations,
                initial_compliance=scale, design=x.tolist(), final_parents=parents, history=history,
                final_compliance=state["compliance"])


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

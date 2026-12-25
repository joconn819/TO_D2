#!/usr/bin/env python3
"""Bounded descent test for design-dependent adaptive Q1 selection."""
import argparse
import json
from pathlib import Path
import sys
import tempfile

import numpy as np

from adaptive_optimized_ladder import native, ROOT
sys.path.insert(0, str(ROOT / "tools"))
from local_transfer_case import projected_step
from patch_indicator_reference import assemble


def study(executable, directory, dimension, elastic, freeze_selection=False):
    physics = "elasticity" if elastic else "heat"
    n = 4 if dimension == 3 else 8
    nx, ny = (2*n, n) if elastic and dimension == 2 else (n, n)
    width = 2. if elastic else 1.
    mesh = dict(nx=nx, ny=ny, width=width, height=1.)
    shape = (ny, nx)
    if dimension == 3:
        mesh.update(nz=n, depth=1.)
        shape = (n, ny, nx)
    count = int(np.prod(shape))
    mesh["roles"] = [0]*count
    material = (dict(young_modulus=1., void_modulus=.001, poisson_ratio=.3)
                if elastic else dict(conductivity=1., void_conductivity=.001))
    load = dict(vertical_traction=-1.) if elastic else dict(source=1.)
    design = [.4]*count

    def evaluate(x, policy, parents=None):
        request = dict(mesh, **material, **load, design=x, filter_radius=.38, policy=policy)
        if parents is not None:
            request["fixed_parents"] = parents
        return native(executable, request, physics, directory)

    state = evaluate(design, "adaptive_patch")
    parents = state["selected_parents"] if freeze_selection else None
    if freeze_selection:
        state = evaluate(design, "fixed_patch", parents)
    history = []
    reason = "update_limit"
    for iteration in range(61):
        proposal = projected_step(design, state["gradient"], state["volume_gradient"], .4, .05)
        direction = np.array(proposal)-design
        change = float(np.max(np.abs(direction)))
        objective = state["compliance"]
        slope = float(np.dot(state["gradient"], direction))
        history.append(dict(iteration=iteration, compliance=objective, volume=state["volume"],
                            projected_change=change, slope=slope))
        if freeze_selection:
            history[-1]["parents"] = parents
        if abs(state["volume"]-.4) > 1e-8:
            raise ValueError("volume gate failed")
        if change <= .001:
            reason = "projected_change"
            break
        if iteration == 60:
            break
        if slope >= 0:
            reason = "non_descent_direction"
            break
        accepted = False
        for backtrack in range(13):
            alpha = 2.**(-backtrack)
            trial = (np.asarray(design)+alpha*direction).tolist()
            candidate = evaluate(trial, "fixed_patch", parents) if freeze_selection else evaluate(trial, "adaptive_patch")
            if candidate["compliance"] <= objective + 1e-4*alpha*slope:
                history[-1]["step"] = alpha
                history[-1]["backtracks"] = backtrack
                if freeze_selection:
                    proposed = evaluate(trial, "adaptive_patch")
                    if proposed["compliance"] <= candidate["compliance"]:
                        history[-1]["reselected"] = set(proposed["selected_parents"]) != set(parents)
                        parents = proposed["selected_parents"]
                        candidate = proposed
                    else:
                        history[-1]["reselected"] = False
                design, state = trial, candidate
                accepted = True
                break
        if not accepted:
            reason = "line_search_limit"
            break
    common = evaluate(design, "uniform")
    rho = np.array(common["physical_density"]).reshape(shape)
    coefficient = .001 + .999*rho**3
    fine = coefficient
    for axis in range(dimension):
        fine = fine.repeat(2, axis=axis)
    lengths = [width, 1.] + ([1.] if dimension == 3 else [])
    independent = assemble(fine, elastic, lengths, -1. if elastic else 1.)
    reference = float(independent["rhs"] @ independent["u"])
    gap = abs(reference-common["compliance"])/max(1., abs(reference))
    if gap > 2e-7:
        raise ValueError("uniform reference mismatch")
    if any(b["compliance"] > a["compliance"] + 1e-10*max(1., a["compliance"])
           for a, b in zip(history, history[1:])):
        raise ValueError("accepted objective increased")
    return dict(physics=physics, dimension=dimension, shape=shape, freeze_selection=freeze_selection, stop_reason=reason,
                design=design, history=history, uniform_compliance=reference,
                independent_relative_gap=gap)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--freeze-selection", action="store_true")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temporary:
        results = {}
        for dim in (2, 3):
            for elastic in (False, True):
                key = f"{'elasticity' if elastic else 'heat'}-{dim}d"
                results[key] = study(args.executable.resolve(), Path(temporary), dim, elastic, args.freeze_selection)
                print(key, results[key]["stop_reason"], len(results[key]["history"])-1, flush=True)
    args.output.write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")

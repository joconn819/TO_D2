#!/usr/bin/env python3
"""Bounded projected feasible descent for a separate-load bracket seed."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from rutsch_separate_volume_reference import SeparateReference


def run(seed):
    data = json.loads(seed.read_text())
    grid = data["grid"]
    if grid not in (40, [20, 20, 2]) or data["stress_case"] != "vertical" or data["displacement_case"] != "horizontal":
        raise ValueError("requires a 40-grid or 20x20x2 separate-load seed")
    depth = grid[2] if isinstance(grid, list) else 0
    floor, padding = data.get("stiffness_floor", 1e-6), data.get("padding", "active")
    ref = SeparateReference(20 if depth else 40, data["displacement_limit"], depth,
                            data.get("stress_limit", 70.), floor, padding)
    error = ref.check_derivative()
    ref.evaluations, ref.cached_x, ref.best_feasible = 0, None, None
    x = np.asarray(data["design"], dtype=float)
    if x.shape != (ref.p.ns,) or np.any(~np.isfinite(x)) or np.any(x < 1e-9) or np.any(x > 1.):
        raise ValueError("invalid seed")
    values, gradients, metrics = ref.evaluate(x)
    if np.any(values[1:] > 0.):
        raise ValueError("seed must be feasible")
    history = [dict(update=0, **metrics)]
    multipliers = np.zeros(2)
    reason = "iteration limit"
    for iteration in range(60):
        g = gradients[0]/max(np.max(abs(gradients[0])), 1e-30)
        scales = np.maximum(np.max(abs(gradients[1:]), axis=1), 1e-30)
        jac = gradients[1:]/scales[:, None]
        accepted = False
        for move in (.05, .02, .008, .0032):
            lower, upper = np.maximum(1e-9-x, -move), np.minimum(1.-x, move)
            # Request a small interior margin to accommodate nonlinear curvature.
            target = (-np.maximum(1e-7, .1*move**2)-values[1:])/scales
            def dual(lam):
                d = np.clip(-g-lam @ jac, lower, upper)
                q = g @ d + .5*(d @ d) + lam @ (jac @ d-target)
                return -float(q), -(jac @ d-target)
            fit = minimize(dual, multipliers, jac=True, method="L-BFGS-B",
                           bounds=[(0., None)]*2,
                           options=dict(maxiter=100, ftol=1e-15, gtol=1e-10))
            multipliers = fit.x
            direction = np.clip(-g-multipliers @ jac, lower, upper)
            slope = float(g @ direction)
            if slope >= -1e-12 or np.any(jac @ direction > target+1e-7):
                continue
            for power in range(12):
                if ref.evaluations >= 200:
                    reason = "evaluation limit"
                    break
                step = .5**power
                trial = x+step*direction
                v, dg, m = ref.evaluate(trial)
                # Compare the physical objective with the unscaled slope.
                actual_slope = float(gradients[0] @ direction)
                if np.all(v[1:] <= 0.) and v[0] <= values[0]+1e-4*step*actual_slope:
                    x, values, gradients, metrics = trial, v, dg, m
                    history.append(dict(update=iteration+1, step=step, move=move, **metrics))
                    accepted = True
                    break
            if accepted or reason == "evaluation limit":
                break
        if not accepted:
            if reason != "evaluation limit":
                reason = "no feasible descent step"
            break
    return dict(grid=grid, method="projected_feasible_direction",
                stress_case="vertical", displacement_case="horizontal",
                displacement_measure="absolute_horizontal",
                displacement_limit=data["displacement_limit"], stress_limit=data["stress_limit"],
                stiffness_floor=floor, padding=padding, beta=5., ks_parameter=40.,
                iteration_cap=60, evaluation_cap=200, evaluations=ref.evaluations,
                iterations=len(history)-1, stop_reason=reason, ks_feasible=True,
                directional_relative_error=error, seed=str(seed), **metrics,
                history=history, design=x.tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.seed), indent=2, allow_nan=False)+"\n")

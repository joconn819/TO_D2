#!/usr/bin/env python3
"""Bounded scaled local augmented Lagrangian for the source-grid bracket."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from rutsch_local_linearization import linearize
from rutsch_volume_al_pilot import Pilot


def run(seed, padding="active"):
    data = json.loads(seed.read_text())
    if data["grid"] != [200, 200] or data["stiffness_floor"] != 0.:
        raise ValueError("requires an exact-stiffness source-grid seed")
    pilot = Pilot(200, 0., padding)
    x = np.asarray(data["design"], dtype=float)
    if x.shape != (pilot.ns,) or not np.all(np.isfinite(x)) or np.any(x < 1e-9) or np.any(x > 1.):
        raise ValueError("invalid seed")
    objective, _, _, _ = linearize(pilot, x)
    scale = max(float(np.max(abs(objective))), 1e-30)
    evaluations = 1
    count = pilot.nstress+pilot.nd
    multipliers = np.zeros(count)
    best, best_metrics = None, None
    candidate = x.copy()
    history, stages = [], []
    least_violation = float("inf")

    def evaluate(y, penalties, gradient):
        nonlocal evaluations, best, best_metrics, candidate, least_violation
        if evaluations >= 100:
            raise RuntimeError("evaluation limit")
        evaluations += 1
        candidate = y.copy()
        result = pilot.evaluate(y, 5., multipliers, penalties, gradient, details=True)
        if gradient:
            value, derivative, g, metrics = result
        else:
            value, g, metrics = result
            derivative = None
        least_violation = min(least_violation, float(max(0., np.max(g))))
        if np.max(g) <= 0. and (best is None or metrics["volume"] < best_metrics["volume"]):
            best, best_metrics = y.copy(), metrics.copy()
            history.append(dict(evaluation=evaluations, beta=5., **metrics))
        return value/scale, None if derivative is None else derivative/scale, g

    penalties = np.ones(count)
    evaluate(x, penalties, False)
    reason = "outer_limit"
    for penalty in (100., 1000., 10000., 100000.):
        # Convert the scaled objective penalty to the physical volume units
        # used by Pilot.evaluate. Each local inequality has its own multiplier.
        penalties = np.full(count, scale*penalty)
        cache_x = cache_result = None

        def objective(y):
            nonlocal cache_x, cache_result
            if cache_x is not None and np.array_equal(y, cache_x):
                return cache_result
            if evaluations >= 84:
                raise RuntimeError("optimization limit")
            value, gradient, _ = evaluate(y, penalties, True)
            cache_x, cache_result = y.copy(), (value, gradient)
            return cache_result

        try:
            fit = minimize(objective, x, jac=True, method="L-BFGS-B",
                           bounds=[(1e-9, 1.)]*x.size,
                           options=dict(maxiter=20, maxfun=40, ftol=1e-13, gtol=1e-8))
            x = fit.x
            _, _, g = evaluate(x, penalties, False)
            multipliers = np.maximum(0., multipliers+penalties*g)
            stages.append(dict(penalty=penalty, evaluation=evaluations,
                               maximum_violation=float(max(0., np.max(g)))))
        except RuntimeError as error:
            if str(error) != "optimization limit":
                raise
            reason = "evaluation_limit"
            break
    # Restore the last trial along the segment to a checked solid anchor.
    trial = candidate.copy()
    penalties = np.ones(count)
    _, _, anchor = evaluate(np.ones_like(trial), penalties, False)
    if np.max(anchor) > 0.:
        raise ValueError("solid anchor infeasible")
    lo, hi = 0., 1.
    while evaluations < 100:
        alpha = (lo+hi)/2
        _, _, g = evaluate(trial+alpha*(1.-trial), penalties, False)
        if np.max(g) <= 0.:
            hi = alpha
        else:
            lo = alpha
    if best is None:
        raise ValueError("no feasible design")
    return dict(grid=[200, 200], stiffness_floor=0., padding=padding,
                method="scaled_local_augmented_lagrangian", objective_scale=scale,
                evaluation_cap=100, evaluations=evaluations, stop_reason=reason,
                seed=str(seed), history=history, stages=stages,
                least_violation=least_violation, design=best.tolist(), **best_metrics)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=Path)
    parser.add_argument("--padding", choices=("active", "zero_exterior", "boundary_solid"), default="active")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.seed, args.padding), indent=2, allow_nan=False)+"\n")

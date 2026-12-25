#!/usr/bin/env python3
"""Bounded stress-only scaled augmented Lagrangian screen for the source bracket."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from rutsch_source_feasible import Reference


def run(seed):
    data = json.loads(seed.read_text())
    if data["grid"] != [200, 200] or data["stiffness_floor"] != 0. or data["padding"] != "zero_exterior":
        raise ValueError("requires the exact-stiffness source-grid seed")
    ref = Reference()
    x = np.asarray(data["design"], dtype=float)
    if x.shape != (ref.p.ns,) or np.any(~np.isfinite(x)) or np.any(x < 1e-9) or np.any(x > 1.):
        raise ValueError("invalid seed")
    v, g, m = ref.evaluate(x)
    if np.any(v[1:] > 0.):
        raise ValueError("requires feasible seed")
    scale = float(np.max(abs(g[0])))
    best, best_metrics = x.copy(), m
    candidate, candidate_v, candidate_m = x.copy(), v.copy(), m
    history = [dict(evaluation=1, beta=5., **m)]
    multiplier = np.array([10.])
    reason = "outer_limit"
    cache_x = cache_result = None
    for outer in range(5):
        penalty = 1e4 * 10**outer

        def objective(y):
            nonlocal cache_x, cache_result, best, best_metrics
            nonlocal candidate, candidate_v, candidate_m
            if cache_x is not None and np.array_equal(y, cache_x):
                return cache_result
            if ref.evaluations >= 85:
                raise RuntimeError("optimization limit")
            a, b, metrics = ref.evaluate(y)
            if np.all(a[1:2] <= 0.) and a[0] < best_metrics["volume"]:
                best, best_metrics = y.copy(), metrics
                history.append(dict(evaluation=ref.evaluations, beta=5., **metrics))
            candidate, candidate_v, candidate_m = y.copy(), a.copy(), metrics
            shifted = np.maximum(0., multiplier+penalty*a[1:2])
            value = a[0]/scale + float((shifted @ shifted-multiplier @ multiplier)/(2*penalty))
            cache_x, cache_result = y.copy(), (value, b[0]/scale+shifted @ b[1:2])
            return cache_result

        try:
            fit = minimize(objective, x, jac=True, method="L-BFGS-B",
                           bounds=[(1e-9, 1.)]*x.size,
                           options=dict(maxiter=25, maxfun=45, ftol=1e-13, gtol=1e-8))
        except RuntimeError as error:
            if str(error) != "optimization limit":
                raise
            reason = "evaluation_limit"
            break
        x = fit.x
        cache_x, cache_result = None, None
        if ref.evaluations >= 85:
            reason = "evaluation_limit"
            break
        objective(x)
        multiplier = np.maximum(0., multiplier+penalty*candidate_v[1:2])

    # Reserve the remaining evaluations for restoring the final trial toward solid.
    if np.any(candidate_v[1:2] > -1e-7):
        low, high = 0., 1.
        direction = 1.-candidate
        for _ in range(100-ref.evaluations):
            alpha = (low+high)/2
            trial = candidate+alpha*direction
            a, _, metrics = ref.evaluate(trial)
            if np.all(a[1:2] <= -1e-7):
                high = alpha
                if a[0] < best_metrics["volume"]:
                    best, best_metrics = trial.copy(), metrics
                    history.append(dict(evaluation=ref.evaluations, beta=5., **metrics))
            else:
                low = alpha
    return dict(grid=[200, 200], stiffness_floor=0., padding="zero_exterior",
                method="source_stress_only_scaled_augmented_screen", ks_parameter=2000.,
                constrained_families=["stress"],
                evaluation_cap=100, evaluations=ref.evaluations, stop_reason=reason,
                objective_scale=scale, seed=str(seed), history=history,
                design=best.tolist(), **best_metrics)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.seed), indent=2, allow_nan=False)+"\n")

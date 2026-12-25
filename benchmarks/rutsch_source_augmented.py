#!/usr/bin/env python3
"""Bounded augmented-Lagrangian screen on the exact source-grid bracket."""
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
    values, _, metrics = ref.evaluate(x)
    if np.any(values[1:] > 0.):
        raise ValueError("requires a feasible seed")
    best, best_metrics = x.copy(), metrics
    multiplier = np.array([.001, .25])
    history = [dict(update=0, beta=5., **metrics)]
    reason = "outer_limit"
    cache_x, cache_value = None, None
    for outer in range(5):
        penalty = 10.*10**outer
        def objective(y):
            nonlocal cache_x, cache_value, best, best_metrics
            if cache_x is not None and np.array_equal(y, cache_x):
                return cache_value
            if ref.evaluations >= 100:
                raise RuntimeError("evaluation limit")
            v, g, m = ref.evaluate(y)
            if np.all(v[1:] <= 0.) and v[0] < best_metrics["volume"]:
                best, best_metrics = y.copy(), m
                history.append(dict(update=ref.evaluations, beta=5., **m))
            shifted = np.maximum(0., multiplier+penalty*v[1:])
            value = v[0]+float((shifted @ shifted-multiplier @ multiplier)/(2*penalty))
            cache_x, cache_value = y.copy(), (value, g[0]+shifted @ g[1:])
            return cache_value
        try:
            fit = minimize(objective, x, jac=True, method="L-BFGS-B",
                           bounds=[(1e-9, 1.)]*x.size,
                           options=dict(maxiter=30, maxfun=60, ftol=1e-13, gtol=1e-9))
        except RuntimeError as error:
            if str(error) != "evaluation limit":
                raise
            reason = "evaluation_limit"
            break
        x = fit.x
        # The cached evaluation may be a rejected line-search trial.
        if ref.evaluations >= 99:
            reason = "evaluation_limit"
            break
        v, _, _ = ref.evaluate(x)
        multiplier = np.maximum(0., multiplier+penalty*v[1:])
        cache_x, cache_value = None, None
    return dict(grid=[200, 200], stiffness_floor=0., padding="zero_exterior",
                method="source_ks_augmented_screen", ks_parameter=2000.,
                evaluation_cap=100, evaluations=ref.evaluations, stop_reason=reason,
                seed=str(seed), history=history, design=best.tolist(), **best_metrics)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.seed), indent=2, allow_nan=False)+"\n")

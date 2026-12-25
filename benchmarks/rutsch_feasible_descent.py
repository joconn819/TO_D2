#!/usr/bin/env python3
"""Feasibility-preserving descent from an archived conservative KS field."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from rutsch_feasible_volume_reference import Reference


def run(seed):
    data = json.loads(seed.read_text())
    n = data["grid"]
    if n not in (20, 40) or data["beta"] != 5. or data["stiffness_floor"] != 1e-6:
        raise ValueError("incompatible KS seed")
    ref = Reference(n)
    x = np.asarray(data["design"], dtype=float)
    values, gradients, _ = ref.evaluate(x)
    if np.any(values[1:] > 1e-9):
        raise ValueError("seed is not KS feasible")
    history = []
    reason = "iteration budget reached"
    for iteration in range(100):
        g0 = gradients[0]/max(np.max(abs(gradients[0])), 1e-30)
        jac = gradients[1:]
        target = -.5*values[1:]
        lo, hi = np.maximum(1e-9-x, -.05), np.minimum(1.-x, .05)
        def dual(lam):
            d = np.clip(-g0-lam @ jac, lo, hi)
            q = g0 @ d + .5*(d @ d) + lam @ (jac @ d-target)
            return -float(q), -(jac @ d-target)
        fit = minimize(dual, np.zeros(2), jac=True, method="L-BFGS-B",
                       bounds=[(0., None)]*2, options=dict(maxiter=100, ftol=1e-14))
        direction = np.clip(-g0-fit.x @ jac, lo, hi)
        slope = float(gradients[0] @ direction)
        if slope >= -1e-12:
            reason = "no descent direction"
            break
        accepted = False
        for power in range(12):
            if ref.evaluations >= 199:
                reason = "200-state evaluation budget exhausted"
                break
            alpha = .5**power
            trial = x+alpha*direction
            v, g, metrics = ref.evaluate(trial)
            if np.all(v[1:] <= 1e-9) and v[0] <= values[0]+1e-4*alpha*slope:
                x, values, gradients = trial, v, g
                history.append(dict(iteration=iteration+1, step=alpha, **metrics))
                accepted = True
                break
        if not accepted:
            if ref.evaluations < 199:
                reason = "feasible line search stopped"
            break
    used = ref.evaluations
    ref.cached_x = None
    ref.evaluations = 0
    _, _, metrics = ref.evaluate(x)
    return dict(grid=n, method="feasible_ks_descent", beta=5., stiffness_floor=1e-6,
                ks_parameter=40., iteration_cap=100, evaluation_cap=200,
                evaluations=used, stop_reason=reason, iterations=len(history),
                **metrics, history=[dict(beta=5., **metrics)], steps=history,
                seed=str(seed), design=x.tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.seed), indent=2, allow_nan=False)+"\n")

#!/usr/bin/env python3
"""Screen a separable reciprocal approximation on the separate-load bracket."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from rutsch_source_feasible import Reference


def proposal(x, values, gradients, asymptote, move, multipliers):
    scales = np.maximum(np.max(abs(gradients), axis=1), 1e-30)
    g = gradients/scales[:, None]
    lower, upper = x-asymptote, x+asymptote
    # Positive reciprocal coefficients give a convex separable approximation.
    regularizer = .001*np.maximum(abs(g), 1e-3)
    p = asymptote**2*(np.maximum(g, 0.)+regularizer)
    q = asymptote**2*(np.maximum(-g, 0.)+regularizer)
    span = np.minimum(move, .9*asymptote)
    lo, hi = np.maximum(1e-9, x-span), np.minimum(1., x+span)
    def approximation(lam):
        pp, qq = p[0]+lam @ p[1:], q[0]+lam @ q[1:]
        sp, sq = np.sqrt(pp), np.sqrt(qq)
        y = np.clip((sq*upper+sp*lower)/(sp+sq), lo, hi)
        d = y-x
        increments = np.sum(p*d/((upper-y)*(upper-x)) -
                            q*d/((y-lower)*(x-lower)), axis=1)
        return y, increments
    def dual(lam):
        _, inc = approximation(lam)
        constraints = values[1:]/scales[1:]+inc[1:]+1e-6/scales[1:]
        return -float(inc[0]+lam @ constraints), -constraints
    fit = minimize(dual, multipliers, jac=True, method="L-BFGS-B",
                   bounds=[(0., None)]*2,
                   options=dict(maxiter=100, ftol=1e-14, gtol=1e-9))
    y, inc = approximation(fit.x)
    predicted = values[1:]+inc[1:]*scales[1:]
    return y, fit.x, predicted, bool(fit.success)


def run(seed):
    data = json.loads(seed.read_text())
    if data["grid"] != [200, 200] or data["stiffness_floor"] != 0. or data["padding"] != "zero_exterior":
        raise ValueError("requires the exact-stiffness source-grid seed")
    ref = Reference()
    x = np.asarray(data["design"], dtype=float)
    if x.shape != (ref.p.ns,) or np.any(~np.isfinite(x)) or np.any(x < 1e-9) or np.any(x > 1.):
        raise ValueError("invalid seed")
    values, gradients, metrics = ref.evaluate(x)
    if np.any(values[1:] > 0.):
        raise ValueError("seed must satisfy both KS constraints")
    history = [dict(update=0, beta=5., **metrics)]
    asymptote = np.full(x.size, .2)
    multipliers = np.ones(2)
    previous = None
    reason = "iteration limit"
    for iteration in range(60):
        accepted = False
        for move in (.1, .03, .01, .003):
            y, dual, predicted, success = proposal(x, values, gradients, asymptote, move, multipliers)
            if np.max(predicted) > 1e-5:
                continue
            slope = float(gradients[0] @ (y-x))
            if slope >= -1e-12:
                continue
            for power in range(8):
                if ref.evaluations >= 100:
                    reason = "evaluation limit"
                    break
                step = .5**power
                trial = x+step*(y-x)
                v, g, m = ref.evaluate(trial)
                if np.all(v[1:] <= 0.) and v[0] <= values[0]+1e-4*step*slope:
                    if previous is not None:
                        trend = (trial-x)*(x-previous)
                        asymptote *= np.where(trend > 0., 1.2, np.where(trend < 0., .7, 1.))
                        asymptote = np.clip(asymptote, .01, 1.)
                    previous, x = x, trial
                    values, gradients, metrics, multipliers = v, g, m, dual
                    history.append(dict(update=iteration+1, beta=5., step=step, move=move,
                                        dual_success=success, **metrics))
                    accepted = True
                    break
            if accepted or reason == "evaluation limit":
                break
        if not accepted:
            if reason != "evaluation limit":
                reason = "no feasible descent step"
            break
    return dict(grid=[200, 200], stiffness_floor=0., padding="zero_exterior",
                method="source_ks_reciprocal_screen", ks_parameter=2000.,
                evaluation_cap=100, evaluations=ref.evaluations, iteration_cap=60,
                iterations=len(history)-1, stop_reason=reason, seed=str(seed),
                history=history, design=x.tolist(), **metrics)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.seed), indent=2, allow_nan=False)+"\n")

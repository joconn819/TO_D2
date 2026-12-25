#!/usr/bin/env python3
"""Bounded local augmented-Lagrangian screen on the source bracket."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from rutsch_volume_al_pilot import Pilot


def run(seed, stress_only=False):
    data = json.loads(seed.read_text())
    if data["grid"] != [200, 200] or data["stiffness_floor"] != 0. or data["padding"] != "zero_exterior":
        raise ValueError("requires an exact-stiffness source-grid seed")
    pilot = Pilot(200, 0., "zero_exterior")
    x = np.asarray(data["design"], dtype=float)
    if x.shape != (pilot.ns,) or np.any(~np.isfinite(x)) or np.any(x < 1e-9) or np.any(x > 1.):
        raise ValueError("invalid seed")
    count = pilot.nstress+pilot.nd
    multipliers = np.zeros(count)
    evaluations = 0
    history = []
    best, best_metrics = None, None
    candidate = None

    def evaluate(y, penalties, gradient=True):
        nonlocal evaluations, best, best_metrics
        if evaluations >= 100:
            raise RuntimeError("evaluation limit")
        evaluations += 1
        out = pilot.evaluate(y, 5., multipliers, penalties, gradient, details=True)
        if gradient:
            value, derivative, g, metrics = out
        else:
            value, g, metrics = out
            derivative = None
        selected = g[:pilot.nstress] if stress_only else g
        if np.max(selected) <= 0. and (best is None or metrics["volume"] < best_metrics["volume"]):
            best, best_metrics = y.copy(), metrics.copy()
            history.append(dict(beta=5., evaluation=evaluations, **metrics))
        return value, derivative, g, metrics

    reason = "outer_limit"
    for penalty in (100., 1000., 10000., 10000.):
        penalties = np.r_[np.full(pilot.nstress, penalty/pilot.nstress),
                          np.full(pilot.nd, penalty/pilot.nd)]
        if stress_only:
            # A zero displacement multiplier and negligible penalty remove its term.
            penalties[pilot.nstress:] = 1e-30
        def objective(y):
            nonlocal candidate
            if evaluations >= 85:
                raise RuntimeError("optimization limit")
            candidate = y.copy()
            value, gradient, _, _ = evaluate(y, penalties)
            return value, gradient
        try:
            fit = minimize(objective, x, jac=True, method="L-BFGS-B",
                           bounds=[(1e-9, 1.)]*x.size,
                           options=dict(maxiter=20, maxfun=40, ftol=1e-13, gtol=1e-9))
        except RuntimeError as error:
            if str(error) != "optimization limit":
                raise
            reason = "evaluation_limit"
            break
        x = fit.x
        if evaluations >= 85:
            reason = "evaluation_limit"
            break
        _, _, g, _ = evaluate(x, penalties, False)
        multipliers = np.maximum(0., multipliers+penalties*g)
        if stress_only:
            multipliers[pilot.nstress:] = 0.
    # Restore the last evaluated trial toward a solid anchor using the reserved
    # evaluations. The stress response need not be monotone along the segment,
    # so retain only explicitly checked feasible points.
    if candidate is not None and evaluations < 100:
        _, _, g, _ = evaluate(np.ones_like(candidate), np.ones(count), False)
        selected = g[:pilot.nstress] if stress_only else g
        if np.max(selected) <= 0.:
            low, high = 0., 1.
            while evaluations < 100:
                alpha = (low+high)/2
                trial = candidate+alpha*(1.-candidate)
                _, _, g, _ = evaluate(trial, np.ones(count), False)
                selected = g[:pilot.nstress] if stress_only else g
                if np.max(selected) <= 0.:
                    high = alpha
                else:
                    low = alpha
    if best is None:
        raise ValueError("no feasible iterate within the evaluation budget")
    return dict(grid=[200, 200], stiffness_floor=0., padding="zero_exterior",
                method="local_augmented_lagrangian_screen", constrained_families=(
                    ["stress"] if stress_only else ["stress", "displacement"]),
                evaluation_cap=100, evaluations=evaluations, stop_reason=reason,
                seed=str(seed), history=history, design=best.tolist(), **best_metrics)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=Path)
    parser.add_argument("--stress-only", action="store_true")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.seed, args.stress_only), indent=2, allow_nan=False)+"\n")

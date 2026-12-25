#!/usr/bin/env python3
"""Bounded feasible restoration for the separate-load bracket pilot."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from rutsch_separate_volume_reference import SeparateReference


def run(seed):
    data = json.loads(seed.read_text())
    if data["grid"] != [20, 20, 2] or data["stress_case"] != "vertical" or data["displacement_case"] != "horizontal":
        raise ValueError("requires a 20x20x2 separate-load seed")
    ref = SeparateReference(20, data["displacement_limit"], 2, data["stress_limit"])
    x0 = np.asarray(data["design"], dtype=float)
    if x0.shape != (ref.p.ns,) or np.any(~np.isfinite(x0)) or np.any(x0 < 1e-9) or np.any(x0 > 1.):
        raise ValueError("invalid seed")
    derivative_error = ref.check_derivative()
    ref.evaluations, ref.cached_x, ref.best_feasible = 0, None, None
    solid = np.ones_like(x0)
    v0 = ref.evaluate(x0)[0]
    vs = ref.evaluate(solid)[0]
    if np.any(v0[1:] > 0.) or np.any(vs[1:] >= -1e-5):
        raise ValueError("seed and strictly feasible solid anchor required")
    candidate, candidate_volume = x0.copy(), float(v0[0])
    iterations = 0

    def evaluate(x):
        nonlocal candidate, candidate_volume
        if ref.evaluations >= 165 and not np.array_equal(x, ref.cached_x):
            raise RuntimeError("optimization evaluation budget exhausted")
        values, gradients, _ = ref.evaluate(x)
        if np.max(values[1:]) <= 1e-3 and values[0] < candidate_volume:
            candidate, candidate_volume = x.copy(), float(values[0])
        return values, gradients

    def objective(x):
        v, g = evaluate(x)
        return 200*v[0], 200*g[0]

    constraints = dict(type="ineq", fun=lambda x: -1e-5-evaluate(x)[0][1:],
                       jac=lambda x: -evaluate(x)[1][1:])

    def callback(_):
        nonlocal iterations
        iterations += 1

    try:
        result = minimize(objective, x0, jac=True, method="SLSQP",
                          bounds=[(1e-9, 1.)]*x0.size, constraints=[constraints],
                          callback=callback, options=dict(maxiter=60, ftol=1e-9))
        reason, success = str(result.message), bool(result.success)
    except RuntimeError as exc:
        if "evaluation budget exhausted" not in str(exc):
            raise
        reason, success = str(exc), False

    # Find a feasible point along the segment to the verified solid anchor.
    # The best already-feasible point remains available as a fallback.
    best_volume, best = ref.best_feasible[0], ref.best_feasible[1].copy()
    lo, hi = 0., 1.
    values = ref.evaluate(candidate)[0]
    if np.all(values[1:] <= 0.):
        best = candidate.copy()
        best_volume = float(values[0])
        hi = 0.
    else:
        for _ in range(28):
            mid = .5*(lo+hi)
            trial = (1-mid)*candidate+mid*solid
            values = ref.evaluate(trial)[0]
            if np.all(values[1:] <= -1e-8):
                hi = mid
                if values[0] < best_volume:
                    best = trial
                    best_volume = float(values[0])
            else:
                lo = mid
    used = ref.evaluations
    ref.cached_x, ref.evaluations = None, 0
    _, _, metrics = ref.evaluate(best)
    return dict(grid=[20, 20, 2], method="restored_separate_load_slsqp_ks",
                stress_case="vertical", displacement_case="horizontal",
                displacement_measure="absolute_horizontal",
                displacement_limit=data["displacement_limit"], stress_limit=data["stress_limit"],
                stiffness_floor=1e-6, beta=5., ks_parameter=40., objective_scale=200.,
                iteration_cap=60, evaluation_cap=200, optimization_evaluation_cap=165,
                evaluations=used, iterations=iterations, success=success, stop_reason=reason,
                restoration_fraction=hi, directional_relative_error=derivative_error,
                ks_feasible=bool(max(metrics["stress_ks_residual"], metrics["displacement_ks_residual"]) <= 1e-9),
                seed=str(seed), **metrics, history=[dict(beta=5., **metrics)], design=best.tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.seed), indent=2, allow_nan=False)+"\n")

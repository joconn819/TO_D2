#!/usr/bin/env python3
"""Audit two-load worst-case histories and look for feasible descent at the final fields."""
import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from worst_case_elasticity_2d import filter_matrix, read_density_vtu, solve_load_case


def audit(directory):
    case = json.loads((directory/"case.json").read_text())
    prefix = directory / case["name"]
    report = json.loads(prefix.with_suffix(".optimization.json").read_text())
    with prefix.with_suffix(".csv").open() as stream:
        history = list(csv.DictReader(stream))
    with prefix.with_suffix(".linear-solves.csv").open() as stream:
        residuals = [float(r["relative_true_residual"]) for r in csv.DictReader(stream)]
    cap = case["optimization"]["iterations"]
    tol = case["optimization"]["change_tolerance"]
    fraction = case["optimization"]["volume_fraction"]
    changes = [float(r["max_design_change"]) for r in history[1:]]
    reached = changes[-1] <= tol
    if (len(history) != report["iterations"]+1 or len(residuals) != 2*len(history) or
            any(not math.isfinite(r) or r > 1e-8 for r in residuals) or
            any(not abs(float(r["volume_fraction"])-fraction) < 1e-9 for r in history) or
            any(c <= tol for c in changes[:-1]) or (not reached and len(changes) != cap) or
            report["stop_reason"] != ("change_tolerance" if reached else "iteration_limit")):
        raise ValueError("history does not meet solve, stopping or volume requirements")
    loads = case["load"]["cases"]
    rho = read_density_vtu(prefix.with_suffix(".vtu"), case)
    solves = [solve_load_case(case, load, rho, return_gradient=True) for load in loads]
    values = np.array([r["compliance"] for r in solves])
    errors = [abs(v/r["final_compliance"]-1) for v, r in zip(values, report["load_case_responses"])]
    if max(errors+[abs(values.max()/report["final_objective"]-1)]) > 1e-6:
        raise ValueError("independent response mismatch")
    # The epigraph LP minimizes the larger of both affine compliance models
    # over all box-bounded raw designs with the same filtered volume budget.
    h, _ = filter_matrix(case)
    gradients = np.array([r["gradient"].ravel() for r in solves])
    n = rho.size
    lp = linprog(np.r_[np.zeros(n), 1.],
                 A_ub=np.vstack([np.column_stack((gradients @ h, -np.ones(len(loads)))),
                                 np.r_[h.T @ np.ones(n), 0.]]),
                 b_ub=np.r_[gradients @ rho.ravel()-values, n*fraction],
                 bounds=[(case["optimization"].get("minimum_density", .001), 1.)]*n+[(None, None)])
    if not lp.success:
        raise ValueError(lp.message)
    vertex = (h @ lp.x[:-1]).reshape(rho.shape)
    if vertex.mean() > fraction+1e-9:
        raise ValueError("trial violates volume")
    best, step = float(values.max()), 0.
    for alpha in (2.**-k for k in range(1, 13)):
        trial = (1-alpha)*rho+alpha*vertex
        worst = max(solve_load_case(case, load, trial)["compliance"] for load in loads)
        if worst < best:
            best, step = worst, alpha
    return dict(updates=len(changes), stop=report["stop_reason"],
                maximum_residual=max(residuals), compliance_at_20=float(history[20]["compliance"]),
                final_compliances=values.tolist(), maximum_relative_error=float(max(errors)),
                minimum_change=min(changes), last_change=changes[-1],
                linearized_gap=float(values.max()-lp.fun), volume_at_export=float(rho.mean()),
                best_trial_objective=best, best_trial_step=step,
                trial_volume=float(((1-step)*rho+step*vertex).mean()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    results = {f"{opt}/{backend}": audit(args.root/opt/backend)
               for opt in ("OC", "MMA") for backend in ("serial", "cuda")}
    print(json.dumps(results, indent=2, allow_nan=False))

#!/usr/bin/env python3
"""Reassemble and audit fixed-parameter two-field SIMP OC designs."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import spsolve

from heat_uniform_square_center_sink_reference import _assemble, _sink_dofs
from multiload_cantilever_reference import solve_load_case
from patch_indicator_reference import operators
from worst_case_elasticity_2d import filter_matrix


def check(directory, case_path):
    case = json.loads(case_path.read_text())
    nx, ny = case["mesh"]["nx"], case["mesh"]["ny"]
    prefix = directory / case["name"]
    summary = json.loads(prefix.with_suffix(".optimization.json").read_text())
    def rows(suffix):
        with prefix.with_suffix(suffix).open() as stream:
            return list(csv.DictReader(stream))
    x = np.array([float(row["design_value"]) for row in rows(".design.csv")])
    history = rows(".csv")
    solves = rows(".linear-solves.csv")
    if x.size != nx*ny or len(history) != summary["iterations"]+1:
        raise ValueError("invalid design or history")
    search = case["optimization"]["oc_line_search"]
    candidates = sum(row["phase"] == "oc_line_search_candidate" for row in solves)
    if bool(candidates) != search or max(float(row["relative_true_residual"]) for row in solves) > 1e-8:
        raise ValueError("invalid solve trace")
    objectives = np.array([float(row["compliance" if case["physics"] == "elasticity" else "objective"])
                           for row in history])
    if search and np.any(np.diff(objectives) > 1e-8*np.maximum(1., objectives[:-1])):
        raise ValueError("accepted objective increased")
    filt, _ = filter_matrix(case)
    rho = np.clip(filt @ x, 0., 1.)
    volume = float(rho.mean())
    if case["physics"] == "elasticity":
        state = solve_load_case(case, case["load"], rho.reshape(ny, nx), return_gradient=True)
        objective = state["compliance"]
        physical_gradient = state["gradient"].ravel()
    else:
        matrix, rhs = _assemble(nx, ny, rho.reshape(ny, nx))
        free = np.setdiff1d(np.arange(rhs.size), _sink_dofs(nx, ny))
        u = np.zeros_like(rhs)
        u[free] = spsolve(matrix[free][:, free], rhs[free])
        objective = float(rhs @ u)
        corners, ke, _, _ = operators(2, np.array([1/nx, 1/ny]), False)
        cells = np.array([(i, j) for j in range(ny) for i in range(nx)])
        nodes = cells[:, None, :] + corners[None, :, :]
        local = u[nodes[:, :, 1]*(nx+1)+nodes[:, :, 0]]
        energy = np.einsum("bi,ij,bj->b", local, ke, local)
        physical_gradient = -energy*.999*3*rho**2
    gap = abs(objective-summary["final_objective"])/max(1., abs(objective))
    target = case["optimization"]["volume_fraction"]
    if gap > 2e-7 or abs(volume-target) > 1e-8:
        raise ValueError(f"independent response mismatch {gap}, {volume}")
    gradient = np.asarray(filt.T @ physical_gradient)
    gradient /= max(np.max(abs(gradient)), 1e-30)
    vg = np.asarray(filt.T @ np.ones_like(x))/len(x)
    lower = case["optimization"].get("minimum_density", .001)
    def merit(multiplier):
        projected = np.clip(gradient+multiplier*vg, x-1., x-lower)
        return float(projected @ projected + (multiplier*(volume-target))**2)
    # Clipping makes the merit piecewise quadratic. Search every interval.
    lo, hi = x-1., x-lower
    nonzero = vg != 0
    breaks = np.unique(np.concatenate(([0.], ((lo-gradient)[nonzero]/vg[nonzero]),
                                        ((hi-gradient)[nonzero]/vg[nonzero]))))
    breaks = breaks[breaks >= 0.]
    multiplier, best = 0., merit(0.)
    for left, right in zip(breaks, np.r_[breaks[1:], np.inf]):
        midpoint = (left+right)/2 if np.isfinite(right) else left+1.
        active = (gradient+midpoint*vg > lo) & (gradient+midpoint*vg < hi)
        denominator = float(vg[active] @ vg[active] + (volume-target)**2)
        numerator = float(gradient[active] @ vg[active])
        candidate = float(np.clip(-numerator/denominator if denominator else left, left, right))
        value = merit(candidate)
        if value < best:
            multiplier, best = candidate, value
    stationarity = float(np.max(abs(np.clip(gradient+multiplier*vg, x-1., x-lower))))
    if search and summary["stop_reason"] == "change_tolerance" and stationarity > case["optimization"]["change_tolerance"]+1e-6:
        raise ValueError(f"independent stationarity gate failed: {stationarity}, multiplier {multiplier}")
    return dict(objective=objective, relative_gap=gap, volume=volume,
                projected_stationarity=stationarity, updates=summary["iterations"],
                stop_reason=summary["stop_reason"], candidate_solves=candidates,
                objective_increases=int(np.sum(np.diff(objectives) > 1e-9)),
                last_change=float(history[-1]["max_design_change"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--case", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(check(args.directory, args.case), indent=2, allow_nan=False)+"\n")

#!/usr/bin/env python3
"""Independently verify the projected 2D heat OC line-search example."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import spsolve
from scipy.optimize import minimize_scalar

from heat_uniform_square_center_sink_reference import _assemble, _sink_dofs
from projected_ramp_oc import heaviside
from patch_indicator_reference import operators
from worst_case_elasticity_2d import filter_matrix

ROOT = Path(__file__).resolve().parents[1]
CASE = ROOT/"cases/heat-projected-ramp-oc-line-search-16.json"


def check(directory, case_path=CASE):
    case = json.loads(case_path.read_text())
    prefix = directory/case["name"]
    summary = json.loads(prefix.with_suffix(".optimization.json").read_text())
    with prefix.with_suffix(".design.csv").open() as stream:
        x = np.array([float(r["design_value"]) for r in csv.DictReader(stream)])
    with prefix.with_suffix(".csv").open() as stream:
        history = list(csv.DictReader(stream))
    with prefix.with_suffix(".linear-solves.csv").open() as stream:
        solves = list(csv.DictReader(stream))
    has_candidates = any(r["phase"] == "oc_line_search_candidate" for r in solves)
    line_search = case["optimization"].get("oc_line_search", False)
    if len(history) != summary["iterations"]+1 or has_candidates != line_search:
        raise ValueError("missing line-search history")
    objectives = np.array([float(r["objective"]) for r in history])
    if line_search and np.any(np.diff(objectives) > 1e-8*np.maximum(1., objectives[:-1])):
        raise ValueError("accepted objective increased")
    if max(float(r["relative_true_residual"]) for r in solves) > 1e-8:
        raise ValueError("state residual failed")
    filt, _ = filter_matrix(case)
    z = filt @ x
    rho = heaviside(z, .6)[0]
    equivalent = np.cbrt(rho/(1+2.4*(1-rho))).reshape(16, 16)
    matrix, rhs = _assemble(16, 16, equivalent)
    free = np.setdiff1d(np.arange(rhs.size), _sink_dofs(16, 16))
    u = np.zeros_like(rhs)
    u[free] = spsolve(matrix[free][:, free], rhs[free])
    objective = float(rhs @ u)
    gap = abs(objective-summary["final_objective"])/max(1., abs(objective))
    volume = float(heaviside(z, .4)[0].mean())
    if gap > 2e-7 or abs(volume-.4) > 1e-8:
        raise ValueError(f"independent response mismatch {gap}, {volume}")
    corners, ke, _, _ = operators(2, np.array([1/16, 1/16]), False)
    cells = np.array([(i, j) for j in range(16) for i in range(16)])
    nodes = cells[:, None, :]+corners[None, :, :]
    local = u[nodes[:, :, 1]*17+nodes[:, :, 0]]
    energy = np.einsum("bi,ij,bj->b", local, ke, local)
    physical_gradient = -energy*.999*3.4/(1+2.4*(1-rho))**2
    gradient = np.asarray(filt.T @ (physical_gradient*heaviside(z, .6)[1]))
    vg = np.asarray(filt.T @ heaviside(z, .4)[1])/len(x)
    gradient /= max(np.max(abs(gradient)), 1e-30)
    def merit(multiplier):
        projected = np.clip(gradient+multiplier*vg, x-1., x-.001)
        return float(projected @ projected + (multiplier*(volume-.4))**2)
    fitted = minimize_scalar(merit, bounds=(0., 1e5), method="bounded")
    multiplier = float(fitted.x) if merit(fitted.x) < merit(0.) else 0.
    stationarity = float(np.max(abs(np.clip(gradient+multiplier*vg, x-1., x-.001))))
    if summary["stop_reason"] == "change_tolerance" and stationarity > case["optimization"]["change_tolerance"]+1e-6:
        raise ValueError("independent projected stationarity gate failed")
    return dict(objective=objective, relative_gap=gap, volume=volume,
                projected_stationarity=stationarity,
                objective_increases=int(np.sum(np.diff(objectives) > 1e-9)),
                updates=summary["iterations"], stop_reason=summary["stop_reason"],
                candidate_solves=sum(r["phase"] == "oc_line_search_candidate" for r in solves),
                last_change=float(history[-1]["max_design_change"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--case", type=Path, default=CASE)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(check(args.directory, args.case), indent=2, allow_nan=False)+"\n")

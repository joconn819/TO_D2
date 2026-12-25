#!/usr/bin/env python3
"""Independently reanalyze projected RAMP elasticity OC line searches."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

from multiload_cantilever_reference import solve_load_case
from projected_ramp_oc import heaviside
from worst_case_elasticity_2d import filter_matrix

ROOT = Path(__file__).resolve().parents[1]
CASE = ROOT/"cases/elasticity-projected-ramp-oc-line-search-32x16.json"


def check(directory, case_path=CASE):
    case = json.loads(case_path.read_text())
    nx, ny = case["mesh"]["nx"], case["mesh"]["ny"]
    prefix = directory/case["name"]
    summary = json.loads(prefix.with_suffix(".optimization.json").read_text())
    with prefix.with_suffix(".design.csv").open() as stream:
        x = np.array([float(r["design_value"]) for r in csv.DictReader(stream)])
    with prefix.with_suffix(".csv").open() as stream:
        history = list(csv.DictReader(stream))
    with prefix.with_suffix(".linear-solves.csv").open() as stream:
        solves = list(csv.DictReader(stream))
    if len(history) != summary["iterations"]+1 or x.size != nx*ny:
        raise ValueError("invalid design or history")
    line_search = case["optimization"].get("oc_line_search", False)
    candidates = sum(r["phase"] == "oc_line_search_candidate" for r in solves)
    if bool(candidates) != line_search or max(float(r["relative_true_residual"]) for r in solves) > 1e-8:
        raise ValueError("invalid solve trace")
    objectives = np.array([float(r["compliance"]) for r in history])
    if line_search and np.any(np.diff(objectives) > 1e-8*np.maximum(1., objectives[:-1])):
        raise ValueError("accepted objective increased")
    filt, _ = filter_matrix(case)
    z = filt @ x
    rho, derivative = heaviside(z, .6)
    fraction = rho/(1+2.4*(1-rho))
    effective = np.cbrt(fraction).reshape(ny, nx)
    reference_case = dict(case, optimization=dict(case["optimization"], penalty=3.))
    state = solve_load_case(reference_case, case["load"], effective, return_gradient=True)
    objective = state["compliance"]
    gap = abs(objective-summary["final_objective"])/max(1., abs(objective))
    volume = float(heaviside(z, .4)[0].mean())
    if gap > 2e-7 or abs(volume-.4) > 1e-8:
        raise ValueError(f"independent response mismatch {gap}, {volume}")
    chain = 3.4/(3*np.maximum(fraction, 1e-30)**(2/3)*(1+2.4*(1-rho))**2)
    gradient = np.asarray(filt.T @ (state["gradient"].ravel()*chain*derivative))
    gradient /= max(np.max(abs(gradient)), 1e-30)
    vg = np.asarray(filt.T @ heaviside(z, .4)[1])/len(x)
    def merit(multiplier):
        projected = np.clip(gradient+multiplier*vg, x-1., x-.001)
        return float(projected @ projected + (multiplier*(volume-.4))**2)
    fitted = minimize_scalar(merit, bounds=(0., 1e5), method="bounded")
    multiplier = float(fitted.x) if merit(fitted.x) < merit(0.) else 0.
    stationarity = float(np.max(abs(np.clip(gradient+multiplier*vg, x-1., x-.001))))
    if line_search and summary["stop_reason"] == "change_tolerance" and (
            stationarity > case["optimization"]["change_tolerance"]+1e-6):
        raise ValueError("independent stationarity gate failed")
    return dict(objective=objective, relative_gap=gap, volume=volume,
                projected_stationarity=stationarity, updates=summary["iterations"],
                stop_reason=summary["stop_reason"], candidate_solves=candidates,
                objective_increases=int(np.sum(np.diff(objectives) > 1e-9)),
                last_change=float(history[-1]["max_design_change"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--case", type=Path, default=CASE)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(check(args.directory, args.case), indent=2, allow_nan=False)+"\n")

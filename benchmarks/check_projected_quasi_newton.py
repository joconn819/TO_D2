#!/usr/bin/env python3
"""Independently audit fixed robust-projection RAMP search pilots."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import spsolve

from heat_uniform_square_center_sink_reference import _assemble, _sink_dofs
from multiload_cantilever_reference import solve_load_case
from patch_indicator_reference import operators
from projected_ramp_oc import heaviside
from worst_case_elasticity_2d import filter_matrix


def check(directory, case_path):
    case = json.loads(case_path.read_text())
    nx, ny = case["mesh"]["nx"], case["mesh"]["ny"]
    opt = case["optimization"]
    prefix = directory / case["name"]

    def rows(suffix):
        with prefix.with_suffix(suffix).open() as stream:
            return list(csv.DictReader(stream))

    summary = json.loads(prefix.with_suffix(".optimization.json").read_text())
    x = np.array([float(row["design_value"]) for row in rows(".design.csv")])
    history, solves = rows(".csv"), rows(".linear-solves.csv")
    if x.size != nx*ny or len(history) != summary["iterations"]+1:
        raise ValueError("invalid design or history")
    filt, _ = filter_matrix(case)
    z = np.clip(filt @ x, 0., 1.)
    eta, offset, beta = opt.get("projection_threshold", .5), opt["projection_threshold_offset"], opt["projection_beta"]
    rho, derivative = heaviside(z, eta+offset, beta)
    dilated, vd = heaviside(z, eta-offset, beta)
    volume = float(dilated.mean())
    q = opt["ramp_parameter"]
    fraction = rho/(1+q*(1-rho))
    effective = np.cbrt(np.maximum(fraction, 0.))
    chain = (1+q)/(3*np.maximum(effective, 1e-15)**2*(1+q*(1-rho))**2)
    if case["physics"] == "elasticity":
        state = solve_load_case(case, case["load"], effective.reshape(ny, nx), return_gradient=True)
        objective, gradient = state["compliance"], state["gradient"].ravel()*chain
    else:
        matrix, rhs = _assemble(nx, ny, effective.reshape(ny, nx))
        free = np.setdiff1d(np.arange(rhs.size), _sink_dofs(nx, ny))
        u = np.zeros_like(rhs)
        u[free] = spsolve(matrix[free][:, free], rhs[free])
        objective = float(rhs @ u)
        corners, ke, _, _ = operators(2, np.array([1/nx, 1/ny]), False)
        cells = np.array([(i, j) for j in range(ny) for i in range(nx)])
        nodes = cells[:, None, :] + corners[None, :, :]
        local = u[nodes[:, :, 1]*(nx+1)+nodes[:, :, 0]]
        energy = np.einsum("bi,ij,bj->b", local, ke, local)
        gradient = -energy*.999*3*effective**2*chain
    gap = abs(objective-summary["final_objective"])/max(1., abs(objective))
    target = opt["volume_fraction"]
    if gap > 2e-7 or abs(volume-target) > 1e-8:
        raise ValueError(f"independent response mismatch {gap}, {volume}")
    gradient = np.asarray(filt.T @ (gradient*derivative))
    gradient /= max(np.max(abs(gradient)), 1e-30)
    vg = np.asarray(filt.T @ vd)/len(x)
    lo, hi = x-1., x-opt.get("minimum_density", .001)
    breaks = np.unique(np.r_[0., ((lo-gradient)/vg)[vg != 0], ((hi-gradient)/vg)[vg != 0]])
    breaks = breaks[breaks >= 0.]
    multiplier, best = 0., np.inf
    for left, right in zip(breaks, np.r_[breaks[1:], np.inf]):
        mid = (left+right)/2 if np.isfinite(right) else left+1.
        active = (gradient+mid*vg > lo) & (gradient+mid*vg < hi)
        den = float(vg[active] @ vg[active] + (volume-target)**2)
        num = float(gradient[active] @ vg[active])
        candidate = float(np.clip(-num/den if den else left, left, right))
        residual = np.clip(gradient+candidate*vg, lo, hi)
        merit = float(residual @ residual + (candidate*(volume-target))**2)
        if merit < best:
            multiplier, best = candidate, merit
    stationarity = float(np.max(abs(np.clip(gradient+multiplier*vg, lo, hi))))
    values = np.array([float(row["compliance" if case["physics"] == "elasticity" else "objective"])
                       for row in history])
    if np.any(np.diff(values) > 1e-8*np.maximum(1., values[:-1])):
        raise ValueError("accepted objective increased")
    if max(float(row["relative_true_residual"]) for row in solves) > 1e-8:
        raise ValueError("invalid solve trace")
    if summary["stop_reason"] == "change_tolerance" and stationarity > opt["change_tolerance"]+1e-6:
        raise ValueError("independent stationarity gate failed")
    return dict(objective=objective, relative_gap=gap, volume=volume,
                projected_stationarity=stationarity, updates=summary["iterations"],
                stop_reason=summary["stop_reason"], last_change=float(history[-1]["max_design_change"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--case", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(check(args.directory, args.case), indent=2, allow_nan=False)+"\n")

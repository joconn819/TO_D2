#!/usr/bin/env python3
"""Audit a fixed two-field 3D search using independent Q1 assembly."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import convolve
from scipy.optimize import minimize_scalar

from elasticity_3d_q1_reference import solve, read_vtu_density_3d


def check(directory, case_path, check_derivative=False):
    case = json.loads(case_path.read_text())
    mesh, opt = case["mesh"], case["optimization"]
    if (opt.get("material_interpolation", "SIMP") != "SIMP" or
            opt.get("design_filter", "two_field_density") != "two_field_density" or
            opt.get("regularization_type", "none") != "none" or
            opt.get("penalty_continuation_iterations", 0) or case.get("constraints")):
        raise ValueError("audit requires fixed two-field SIMP compliance")
    nx, ny, nz = (mesh[k] for k in ("nx", "ny", "nz"))
    prefix = directory / case["name"]
    def rows(suffix):
        with prefix.with_suffix(suffix).open() as stream:
            return list(csv.DictReader(stream))
    summary = json.loads(prefix.with_suffix(".optimization.json").read_text())
    history, solves = rows(".csv"), rows(".linear-solves.csv")
    x = np.array([float(r["design_value"]) for r in rows(".design.csv")]).reshape(nz, ny, nx)
    lower = opt.get("minimum_density", .001)
    if np.any(~np.isfinite(x)) or np.any(x < lower-1e-12) or np.any(x > 1.+1e-12):
        raise ValueError("invalid design")
    dx, dy, dz = mesh["width"]/nx, mesh["height"]/ny, mesh["depth"]/nz
    radius = opt["filter_radius"]
    reach = [int(np.ceil(radius/h)) for h in (dz, dy, dx)]
    k, j, i = np.ogrid[tuple(slice(-r, r+1) for r in reach)]
    kernel = np.maximum(0., radius-np.sqrt((i*dx)**2+(j*dy)**2+(k*dz)**2))
    norm = convolve(np.ones_like(x), kernel, mode="constant", cval=0.)
    rho = np.clip(convolve(x, kernel, mode="constant", cval=0.)/norm, lower, 1.)
    exported = np.asarray(read_vtu_density_3d(prefix.with_suffix(".vtu")).density)
    # VTU density is written at single precision.
    if np.max(abs(rho-exported)) > 5e-8:
        raise ValueError("filter reconstruction differs from exported density")
    state = solve(case, rho, return_gradient=True)
    physical_gradient = state.pop("physical_gradient")
    gradient = convolve(physical_gradient/norm, kernel, mode="constant", cval=0.).ravel()
    derivative_result = {}
    if check_derivative:
        direction = np.cos(np.arange(x.size)*.37).reshape(x.shape)
        direction[(x < lower+2e-4) | (x > 1.-2e-4)] = 0.
        h = 1e-4
        filtered_direction = convolve(direction, kernel, mode="constant", cval=0.)/norm
        plus = solve(case, rho+h*filtered_direction)["compliance"]
        minus = solve(case, rho-h*filtered_direction)["compliance"]
        fd = (plus-minus)/(2*h)
        adjoint = float(gradient @ direction.ravel())
        gap = abs(fd-adjoint)/max(1e-10, abs(fd), abs(adjoint))
        if gap > 3e-5:
            raise ValueError(f"directional gradient mismatch: {gap}")
        derivative_result["directional_relative_gap"] = gap
    gradient /= max(np.max(abs(gradient)), 1e-30)
    volume_gradient = convolve(np.ones_like(x)/norm, kernel, mode="constant", cval=0.).ravel()/x.size
    flat = x.ravel()
    volume = float(rho.mean())
    residual = volume-opt["volume_fraction"]
    def merit(multiplier):
        projected = np.clip(gradient+multiplier*volume_gradient, flat-1., flat-lower)
        return float(projected @ projected + (multiplier*residual)**2)
    upper = max(1., 2*np.max(abs(gradient)/np.maximum(volume_gradient, 1e-30)))
    fit = minimize_scalar(merit, bounds=(0., upper), method="bounded",
                          options=dict(xatol=1e-10))
    multiplier = float(fit.x) if fit.fun < merit(0.) else 0.
    stationarity = float(np.max(abs(np.clip(gradient+multiplier*volume_gradient, flat-1., flat-lower))))
    gap = abs(state["compliance"]-summary["final_objective"])/max(1., abs(state["compliance"]))
    values = np.array([float(row["compliance"]) for row in history])
    if (gap > 2e-7 or abs(residual) > 1e-8 or state["relative_free_residual"] > 1e-8 or
            len(history) != summary["iterations"]+1 or
            np.any(np.diff(values) > 1e-9*np.maximum(1., values[:-1])) or
            max(float(r["relative_true_residual"]) for r in solves) > 1e-8):
        raise ValueError("response, volume, history or solve gate failed")
    change = float(history[-1]["max_design_change"])
    if summary["stop_reason"] == "change_tolerance" and (
            change > opt["change_tolerance"]+1e-12 or stationarity > opt["change_tolerance"]+1e-6):
        raise ValueError(f"independent stationarity gate failed: {stationarity}")
    return dict(grid=[nx, ny, nz], updates=summary["iterations"], stop_reason=summary["stop_reason"],
                objective=state["compliance"], relative_objective_gap=gap, volume=volume,
                projected_stationarity=stationarity, multiplier=multiplier,
                complementarity=abs(multiplier*residual), last_change=change,
                reference_free_residual=state["relative_free_residual"], **derivative_result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--case", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--check-derivative", action="store_true")
    args = parser.parse_args()
    args.output.write_text(json.dumps(check(args.directory, args.case, args.check_derivative),
                                      indent=2, allow_nan=False)+"\n")

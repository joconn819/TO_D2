#!/usr/bin/env python3
"""Independent projected KKT estimate for the fixed robust RAMP phase-field case."""
import argparse
import csv
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import convolve
from scipy.optimize import minimize_scalar

from elasticity_3d_q1_reference import solve


def audit(case_path, design_path, summary_path):
    case = json.loads(case_path.read_text())
    opt, mesh = case["optimization"], case["mesh"]
    assert opt["material_interpolation"] == "RAMP"
    assert opt["regularization_type"] == "phase_field"
    assert opt["projection_mode"] == "robust_three_field"
    shape = tuple(mesh[k] for k in ("nz", "ny", "nx"))
    spacing = np.array([mesh[k] / n for k, n in zip(
        ("depth", "height", "width"), shape)])
    opener = gzip.open if design_path.suffix == ".gz" else open
    with opener(design_path, "rt") as stream:
        rows = list(csv.DictReader(stream))
    assert [int(r["active_design_index"]) for r in rows] == list(range(np.prod(shape)))
    x = np.array([float(r["design_value"]) for r in rows]).reshape(shape)
    radius = opt["filter_radius"]
    axes = [np.arange(-int(np.ceil(radius / h)), int(np.ceil(radius / h)) + 1) * h
            for h in spacing]
    offsets = np.meshgrid(*axes, indexing="ij", sparse=True)
    kernel = np.maximum(radius - np.sqrt(sum(a*a for a in offsets)), 0)
    norm = convolve(np.ones(shape), kernel, mode="constant", cval=0.)
    filtered = convolve(x, kernel, mode="constant", cval=0.) / norm

    def project(eta):
        beta = opt["projection_beta_final"]
        den = np.tanh(beta*eta) + np.tanh(beta*(1-eta))
        t = np.tanh(beta*(filtered-eta))
        return (np.tanh(beta*eta)+t)/den, beta*(1-t*t)/den

    eta = opt["projection_threshold"]
    offset = opt["projection_threshold_offset"]
    eroded, de = project(eta + offset)
    floor = opt.get("minimum_density", .001)
    de = np.where(eroded > floor, de, 0.)
    eroded = np.maximum(eroded, floor)
    middle, dm = project(eta)
    dilated, dd = project(eta - offset)
    q = opt["ramp_parameter_final"]
    denominator = 1 + q*(1-eroded)
    effective = eroded / denominator
    reference_case = json.loads(json.dumps(case))
    reference_case["optimization"]["penalty"] = 1.
    state = solve(reference_case, effective, maximum_iterations=1500, return_gradient=True)
    compliance_gradient = state["physical_gradient"] * (1+q)/denominator**2
    volume_cell = float(np.prod(spacing))
    weight, length = opt["regularization_weight"], opt["regularization_length_scale"]
    regularization = weight/length * volume_cell * np.sum(middle**2*(1-middle)**2)
    reg_gradient = weight/length * volume_cell * 2*middle*(1-middle)*(1-2*middle)
    for axis, h in enumerate(spacing):
        delta = np.diff(middle, axis=axis)
        coefficient = weight*length*volume_cell / h**2
        regularization += .5*coefficient*np.sum(delta**2)
        lo, hi = [slice(None)]*3, [slice(None)]*3
        lo[axis], hi[axis] = slice(None, -1), slice(1, None)
        reg_gradient[tuple(lo)] -= coefficient*delta
        reg_gradient[tuple(hi)] += coefficient*delta

    def transpose(g):
        return convolve(g/norm, kernel, mode="constant", cval=0.)

    g = transpose(de*compliance_gradient + dm*reg_gradient)
    total_volume = volume_cell*x.size
    v = transpose(dd*volume_cell) / total_volume
    objective = state["compliance"] + regularization
    volume = float(np.mean(dilated))
    summary = json.loads(summary_path.read_text())
    objective_error = abs(objective-summary["final_objective"]) / max(abs(objective), 1e-30)
    volume_error = abs(volume-summary["volume_fraction"])
    assert objective_error < 1e-6, objective_error
    assert volume_error < 1e-8, volume_error
    scale = float(np.max(np.abs(g)))
    g /= scale
    residual = volume-opt["volume_fraction"]

    def projected(lam):
        return np.clip(g+lam*v, x-1., x-floor)

    def merit(lam):
        p = projected(lam)
        return float(np.sum(p*p) + (lam*residual)**2)

    # Search a logarithmic bracket, then refine around every sampled minimum.
    grid = np.r_[0., np.geomspace(1e-4, 1e10, 160)]
    values = [merit(t) for t in grid]
    candidates = [(values[0], 0.)]
    for i in range(1, len(grid)-1):
        if values[i] <= values[i-1] and values[i] <= values[i+1]:
            fit = minimize_scalar(merit, bounds=(grid[i-1], grid[i+1]),
                                  method="bounded", options={"xatol": 1e-9})
            candidates.append((float(fit.fun), float(fit.x)))
    assert values[-1] > min(c[0] for c in candidates), "multiplier bracket exhausted"
    _, multiplier = min(candidates)
    return dict(cells=x.size, objective=float(objective), volume=volume,
                objective_relative_error=objective_error, volume_absolute_error=volume_error,
                state_relative_residual=state["relative_free_residual"],
                state_cg_iterations=state["cg_iterations"], gradient_scale=scale,
                multiplier=multiplier, stationarity=float(np.max(np.abs(projected(multiplier)))),
                complementarity=abs(multiplier*residual),
                positive_constraint_residual=max(0., residual),
                iterations=summary["iterations"], stop_reason=summary["stop_reason"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("case", "design", "summary"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = json.dumps(audit(args.case, args.design, args.summary), indent=2)
    print(result)
    if args.output:
        args.output.write_text(result + "\n")

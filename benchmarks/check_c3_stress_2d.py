#!/usr/bin/env python3
"""Independent Q1 and phase-field KKT audit for the 2D stress stacks."""
import argparse
import csv
import json
from pathlib import Path
import sys

import numpy as np
from scipy.ndimage import convolve
from scipy.optimize import minimize_scalar
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

from check_large_spectral_elasticity import state as elastic_state
from heat_uniform_square_center_sink_reference import _sink_dofs
from patch_indicator_reference import operators

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from case_config import load_case


def heat_state(case, rho):
    ny, nx = rho.shape
    dx, dy = case["mesh"]["width"]/nx, case["mesh"]["height"]/ny
    corners, stiffness, _, _ = operators(2, np.array([dx, dy]), False)
    j, i = np.indices((ny, nx))
    nodes = (j*(nx+1)+i).ravel()[:, None] + corners[:, 1]*(nx+1)+corners[:, 0]
    modulus = .001+.999*rho.ravel()
    matrix = coo_matrix(((modulus[:, None, None]*stiffness).ravel(),
                         (np.repeat(nodes, 4, axis=1).ravel(),
                          np.tile(nodes, (1, 4)).ravel())),
                        shape=((nx+1)*(ny+1),)*2).tocsc()
    rhs = np.zeros(matrix.shape[0])
    np.add.at(rhs, nodes.ravel(), dx*dy/4)
    free = np.setdiff1d(np.arange(len(rhs)), _sink_dofs(nx, ny))
    u = np.zeros_like(rhs)
    u[free] = spsolve(matrix[free][:, free], rhs[free])
    residual = np.linalg.norm((matrix @ u-rhs)[free])/np.linalg.norm(rhs[free])
    local = u[nodes]
    gradient = -.999*np.einsum("bi,ij,bj->b", local, stiffness, local)
    return float(rhs @ u), gradient.reshape(ny, nx), float(residual)


def audit(case_path, design_path, summary_path):
    case = load_case(case_path)
    opt, mesh = case["optimization"], case["mesh"]
    assert opt["material_interpolation"] == "RAMP"
    assert opt["regularization_type"] == "phase_field"
    assert opt["projection_mode"] == "robust_three_field"
    nx, ny = mesh["nx"], mesh["ny"]
    with design_path.open() as stream:
        rows = list(csv.DictReader(stream))
    assert [int(r["active_design_index"]) for r in rows] == list(range(nx*ny))
    x = np.array([float(r["design_value"]) for r in rows]).reshape(ny, nx)
    dx, dy = mesh["width"]/nx, mesh["height"]/ny
    radius = opt["filter_radius"]
    rx, ry = int(np.ceil(radius/dx)), int(np.ceil(radius/dy))
    j, i = np.ogrid[-ry:ry+1, -rx:rx+1]
    kernel = np.maximum(0., radius-np.sqrt((i*dx)**2+(j*dy)**2))
    norm = convolve(np.ones_like(x), kernel, mode="constant")
    filtered = convolve(x, kernel, mode="constant")/norm
    beta = opt["projection_beta_final"]

    def project(eta):
        denominator = np.tanh(beta*eta)+np.tanh(beta*(1-eta))
        t = np.tanh(beta*(filtered-eta))
        return (np.tanh(beta*eta)+t)/denominator, beta*(1-t*t)/denominator

    eta, offset = opt["projection_threshold"], opt["projection_threshold_offset"]
    eroded, de = project(eta+offset)
    floor = opt.get("minimum_density", .001)
    middle, dm = project(eta)
    dilated, dd = project(eta-offset)
    q = opt["ramp_parameter_final"]
    denominator = 1+q*(1-eroded)
    effective = eroded/denominator
    if case["physics"] == "elasticity":
        reference_case = json.loads(json.dumps(case))
        reference_case["optimization"]["penalty"] = 1.
        objective, physical, residual, _, _ = elastic_state(reference_case, effective)
    else:
        objective, physical, residual = heat_state(case, effective)
    physical *= (1+q)/denominator**2
    weight, length = opt["regularization_weight"], opt["regularization_length_scale"]
    cell = dx*dy
    regularization = weight/length*cell*np.sum(middle**2*(1-middle)**2)
    reg_gradient = weight/length*cell*2*middle*(1-middle)*(1-2*middle)
    for axis, h in enumerate((dy, dx)):
        delta = np.diff(middle, axis=axis)
        coefficient = weight*length*cell/h**2
        regularization += .5*coefficient*np.sum(delta**2)
        lo, hi = [slice(None)]*2, [slice(None)]*2
        lo[axis], hi[axis] = slice(None, -1), slice(1, None)
        reg_gradient[tuple(lo)] -= coefficient*delta
        reg_gradient[tuple(hi)] += coefficient*delta
    transpose = lambda g: convolve(g/norm, kernel, mode="constant")
    gradient = transpose(de*physical+dm*reg_gradient)
    volume_gradient = transpose(dd)/x.size
    volume = float(dilated.mean())
    objective += regularization
    summary = json.loads(summary_path.read_text())
    gap = abs(objective-summary["final_objective"])/max(abs(objective), 1e-30)
    assert gap < 1e-6 and abs(volume-summary["volume_fraction"]) < 1e-8, (
        gap, volume, objective, regularization, summary["final_objective"])
    assert residual < 1e-8, residual
    scale = float(np.max(abs(gradient)))
    gradient /= scale
    constraint = volume-opt["volume_fraction"]

    def projected(multiplier):
        return np.clip(gradient+multiplier*volume_gradient, x-1., x-floor)

    def merit(multiplier):
        p = projected(multiplier)
        return float(np.sum(p*p)+(multiplier*constraint)**2)

    grid = np.r_[0., np.geomspace(1e-4, 1e10, 160)]
    values = [merit(t) for t in grid]
    candidates = [(values[0], 0.)]
    for i in range(1, len(grid)-1):
        if values[i] <= values[i-1] and values[i] <= values[i+1]:
            fit = minimize_scalar(merit, bounds=(grid[i-1], grid[i+1]), method="bounded")
            candidates.append((fit.fun, fit.x))
    assert values[-1] > min(c[0] for c in candidates)
    _, multiplier = min(candidates)
    return dict(objective=float(objective), volume=volume, objective_relative_error=float(gap),
                state_relative_residual=residual, stationarity=float(np.max(abs(projected(multiplier)))),
                complementarity=float(abs(multiplier*constraint)), multiplier=float(multiplier),
                positive_constraint_residual=max(0., constraint),
                updates=summary["iterations"], stop_reason=summary["stop_reason"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("case", "design", "summary"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(audit(args.case, args.design, args.summary), indent=2)+"\n")

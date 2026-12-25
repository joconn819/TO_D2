#!/usr/bin/env python3
"""Independent finite-difference projected KKT estimate for a small 3D design."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from scipy.spatial import cKDTree

from check_scoped_stress_displacement_3d import ROOT, stress_response
from elasticity_3d_q1_reference import solve


def check(case_path, design_path):
    case = json.loads(case_path.read_text())
    mesh, opt = case["mesh"], case["optimization"]
    nx, ny, nz = (mesh[k] for k in ("nx", "ny", "nz"))
    with design_path.open() as stream:
        x = np.array([float(r["design_value"]) for r in csv.DictReader(stream)])
    if x.size != nx*ny*nz or x.size > 128:
        raise ValueError("stationarity audit is limited to 128 cells")
    lower = opt.get("minimum_density", .001)
    if np.any(~np.isfinite(x)) or np.any(x < lower-1e-10) or np.any(x > 1.+1e-10):
        raise ValueError("invalid raw design")
    k, j, i = np.indices((nz, ny, nx))
    points = np.stack(((i.ravel()+.5)*mesh["width"]/nx,
                       (j.ravel()+.5)*mesh["height"]/ny,
                       (k.ravel()+.5)*mesh["depth"]/nz), axis=1)
    radius = opt["filter_radius"]
    neighborhoods = cKDTree(points).query_ball_point(points, radius)
    weights = []
    for p, ids in zip(points, neighborhoods, strict=True):
        w = np.maximum(0., radius-np.linalg.norm(points[ids]-p, axis=1))
        weights.append(w/w.sum())
    disp, stress = case["constraints"]
    def load(name):
        return next(l for l in case["load"]["cases"] if l["name"] == name)
    def evaluate(design):
        rho = np.array([w @ design[ids] for ids, w in zip(neighborhoods, weights, strict=True)]).reshape(nz, ny, nx)
        objective = solve(dict(case, load=load(case["load"]["objective_case"])), rho)["compliance"]
        state = solve(dict(case, load=load(disp["load_case"])), rho, point=disp["point"])
        displacement = np.linalg.norm(state["point_displacement"])
        ks, _ = stress_response(case, rho, stress)
        return np.array([objective, rho.mean()-opt["volume_fraction"],
                         (displacement-disp["upper_bound"])/disp["scale"],
                         (ks-stress["upper_bound"])/stress["scale"]])
    def jacobian(step):
        return np.column_stack([(evaluate(x+d)-evaluate(x-d))/(2*step)
                                for d in step*np.eye(x.size)])
    values = evaluate(x)
    jac, finer = jacobian(1e-5), jacobian(5e-6)
    gap = float(np.max(abs(jac-finer)/np.maximum(1., abs(finer))))
    if gap > 1e-5:
        raise ValueError(f"finite difference mismatch {gap}")
    scale = max(float(np.max(abs(jac[0]))), 1e-30)
    def residual(multipliers):
        grad = jac[0]/scale + multipliers @ jac[1:]
        return np.r_[x-np.clip(x-grad, lower, 1.), multipliers*values[1:]]
    fit = least_squares(residual, np.ones(3), bounds=(0., np.inf),
                        xtol=1e-12, ftol=1e-12, gtol=1e-12, max_nfev=2000)
    if not fit.success:
        raise ValueError("multiplier fit failed")
    r = residual(fit.x)
    return dict(compliance=float(values[0]), inequality_names=["volume", "displacement", "stress"],
                inequality_residuals=values[1:].tolist(), fitted_multipliers=fit.x.tolist(),
                projected_stationarity=float(np.max(abs(r[:x.size]))),
                complementarity=float(np.max(abs(r[x.size:]))),
                maximum_violation=float(max(0., np.max(values[1:]))),
                derivative_relative_gap=gap, objective_gradient_scale=scale)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("design", type=Path)
    parser.add_argument("--case", type=Path, default=ROOT/"cases/elasticity-scoped-stress-displacement-tight-3d.json")
    args = parser.parse_args()
    print(json.dumps(check(args.case, args.design), indent=2))

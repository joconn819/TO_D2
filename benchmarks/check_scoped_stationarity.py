#!/usr/bin/env python3
"""Estimate projected KKT residuals for a small named-constraint design."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from check_native_ab import responses
from worst_case_elasticity_2d import filter_matrix

ROOT = Path(__file__).resolve().parents[1]
CASE = ROOT / "cases/elasticity-compression-transverse-tight-2d.json"


def check(case_path, design_path):
    case = json.loads(case_path.read_text())
    x = np.array(json.loads(design_path.read_text())["values"], dtype=float)
    nx, ny = case["mesh"]["nx"], case["mesh"]["ny"]
    if x.size != nx*ny or x.size > 128:
        raise ValueError("stationarity check requires at most 128 design cells")
    filt, _ = filter_matrix(case)
    constraints = case["constraints"]
    target = case["optimization"]["volume_fraction"]
    lower = case["optimization"].get("minimum_density", .001)
    if not np.all(np.isfinite(x)) or np.any(x < lower-1e-10) or np.any(x > 1.+1e-10):
        raise ValueError("design is outside the optimization bounds")

    def evaluate(design):
        density = (filt @ design).reshape(ny, nx)
        values = responses(case, density)
        return np.array([values["compliance"], float(density.mean())-target,
                         *((values[c["type"]]-c["upper_bound"])/c["scale"]
                           for c in constraints)])

    def jacobian(step):
        return np.column_stack([(evaluate(x+d)-evaluate(x-d))/(2*step)
                                for d in step*np.eye(x.size)])

    values = evaluate(x)
    jac = jacobian(1e-5)
    finer = jacobian(5e-6)
    derivative_gap = float(np.max(abs(jac-finer)/np.maximum(1., abs(finer))))
    if derivative_gap > 1e-5:
        raise ValueError(f"finite difference derivatives disagree: {derivative_gap}")
    scale = max(float(np.max(abs(jac[0]))), 1e-30)
    objective_gradient = jac[0]/scale
    gradients = jac[1:]

    def residual(multipliers):
        lagrangian = objective_gradient + multipliers @ gradients
        projected = x-np.clip(x-lagrangian, lower, 1.)
        return np.r_[projected, multipliers*values[1:]]

    fit = least_squares(residual, np.ones(len(values)-1), bounds=(0., np.inf),
                        xtol=1e-12, ftol=1e-12, gtol=1e-12, max_nfev=2000)
    if not fit.success:
        raise ValueError(f"multiplier fit failed: {fit.message}")
    r = residual(fit.x)
    return dict(compliance=float(values[0]), inequality_names=["volume"] +
                [c["type"] for c in constraints],
                inequality_residuals=values[1:].tolist(),
                fitted_multipliers=fit.x.tolist(),
                projected_stationarity=float(np.max(abs(r[:x.size]))),
                complementarity=float(np.max(abs(r[x.size:]))),
                maximum_violation=float(max(0., np.max(values[1:]))),
                derivative_relative_gap=derivative_gap,
                objective_gradient_scale=scale)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("design", type=Path)
    parser.add_argument("--case", type=Path, default=CASE)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(check(args.case, args.design), indent=2,
                                      allow_nan=False)+"\n")

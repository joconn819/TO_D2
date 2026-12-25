#!/usr/bin/env python3
"""Estimate local projected KKT residuals for a bounded bracket pilot."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from rutsch_separate_volume_reference import SeparateReference


def check(path):
    data = json.loads(path.read_text())
    grid = data["grid"]
    depth = grid[2] if isinstance(grid, list) else 0
    n = grid[0] if depth else grid
    ref = SeparateReference(n, data["displacement_limit"], depth, data.get("stress_limit", 70.),
                            data.get("stiffness_floor", 1e-6), data.get("padding", "active"))
    x = np.asarray(data["design"], dtype=float)
    if x.shape != (ref.p.ns,) or np.any(~np.isfinite(x)) or np.any(x < 1e-9) or np.any(x > 1.):
        raise ValueError("invalid design")
    values, gradients, _ = ref.evaluate(x)
    gaps = []
    for phase in (.37, .91):
        direction = np.cos(np.arange(x.size)*phase)
        estimates = []
        for step in (1e-5, 5e-6):
            plus = ref.evaluate(x+step*direction)[0]
            minus = ref.evaluate(x-step*direction)[0]
            estimates.append((plus-minus)/(2*step))
        analytic = gradients @ direction
        gaps.extend(abs(estimate-analytic)/np.maximum(1., abs(analytic)) for estimate in estimates)
    gap = float(np.max(gaps))
    if gap > 2e-5:
        raise ValueError(f"directional derivative mismatch: {gap}")
    scale = max(float(np.max(abs(gradients[0]))), 1e-30)
    objective = gradients[0]/scale

    def residual(multipliers):
        lagrangian = objective + multipliers @ gradients[1:]
        return np.r_[x-np.clip(x-lagrangian, 1e-9, 1.), multipliers*values[1:]]

    fit = least_squares(residual, np.ones(2), bounds=(0., np.inf),
                        xtol=1e-12, ftol=1e-12, gtol=1e-12, max_nfev=2000)
    if not fit.success:
        raise ValueError(f"multiplier fit failed: {fit.message}")
    r = residual(fit.x)
    return dict(grid=grid, volume=float(values[0]), constraint_residuals=values[1:].tolist(),
                fitted_multipliers=fit.x.tolist(), objective_gradient_scale=scale,
                projected_stationarity=float(np.max(abs(r[:x.size]))),
                complementarity=float(np.max(abs(r[x.size:]))),
                maximum_violation=float(max(0., np.max(values[1:]))),
                directional_relative_error=gap)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("field", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(check(args.field), indent=2, allow_nan=False)+"\n")

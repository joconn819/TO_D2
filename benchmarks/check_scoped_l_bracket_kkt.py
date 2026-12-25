#!/usr/bin/env python3
"""Estimate box-projected stationarity for an archived scoped bracket field."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import nnls

from scoped_l_bracket_reference import ScopedBracket


def check(path):
    result = json.loads(path.read_text())
    grid = result["grid"]
    bracket = ScopedBracket(grid[0], grid[2] if len(grid) == 3 else 0,
                            result["stress_limit"], result["displacement_limit"])
    x = np.asarray(result["design"])
    if x.shape != (bracket.n,) or np.any(~np.isfinite(x)) or np.any(x < .05-1e-12) or np.any(x > 1.+1e-12):
        raise ValueError("invalid design")
    _, gradient, constraints, jacobian, metrics = bracket.evaluate(x)
    gap = max(abs(metrics[k]-result["metrics"][k]) for k in metrics)
    if gap > 1e-8 or metrics["state_residual"] > 1e-8:
        raise ValueError(f"reassembly mismatch {gap}")
    scale = max(np.max(abs(gradient)), 1e-30)
    row_scales = np.maximum(np.max(abs(jacobian), axis=1), 1e-30)
    active = constraints >= -1e-3
    interior = (x > .05+1e-7) & (x < 1.-1e-7)
    multipliers = np.zeros(2)
    if np.any(active) and np.any(interior):
        multipliers[active] = nnls((jacobian[active][:, interior]/row_scales[active, None]).T,
                                   -gradient[interior]/scale)[0]
    lag = gradient/scale + multipliers @ (jacobian/row_scales[:, None])
    projected = x-np.clip(x-lag, .05, 1.)
    return dict(grid=grid, volume=metrics["volume"], reassembly_absolute_gap=gap,
                state_residual=metrics["state_residual"], ks_residuals=constraints.tolist(),
                projected_stationarity=float(np.max(abs(projected))),
                scaled_multipliers=multipliers.tolist(),
                complementarity=float(np.max(abs(multipliers*constraints))),
                multiplier_fit="nonnegative least squares on interior design variables",
                active_constraint_tolerance=.001)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("field", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(check(args.field), indent=2, allow_nan=False)+"\n")

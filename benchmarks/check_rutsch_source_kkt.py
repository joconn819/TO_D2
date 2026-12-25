#!/usr/bin/env python3
"""Estimate projected KKT residuals for the source-grid KS pilot."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from rutsch_source_feasible import Reference


def check(path):
    data = json.loads(path.read_text())
    if data["grid"] != [200, 200] or data["ks_parameter"] != 2000.:
        raise ValueError("incompatible source-grid field")
    ref = Reference()
    x = np.asarray(data["design"], dtype=float)
    if x.shape != (ref.p.ns,) or np.any(~np.isfinite(x)) or np.any(x < 1e-9) or np.any(x > 1.):
        raise ValueError("invalid design")
    values, gradients, _ = ref.evaluate(x)
    families = data.get("constrained_families", ["stress", "displacement"])
    if families not in (["stress"], ["stress", "displacement"]):
        raise ValueError("unsupported constraint families")
    indices = [1] if families == ["stress"] else [1, 2]
    values, gradients = values[[0]+indices], gradients[[0]+indices]
    scale = max(float(np.max(abs(gradients[0]))), 1e-30)
    def residual(lam):
        lag = gradients[0]/scale + lam @ gradients[1:]
        return np.r_[x-np.clip(x-lag, 1e-9, 1.), lam*values[1:]]
    fit = least_squares(residual, np.ones(len(indices)), bounds=(0., np.inf),
                        xtol=1e-12, ftol=1e-12, gtol=1e-12, max_nfev=2000)
    if not fit.success:
        raise ValueError(f"multiplier fit failed: {fit.message}")
    r = residual(fit.x)
    return dict(volume=float(values[0]), ks_residuals=values[1:].tolist(),
                fitted_multipliers=fit.x.tolist(), objective_gradient_scale=scale,
                projected_stationarity=float(np.max(abs(r[:x.size]))),
                complementarity=float(np.max(abs(r[x.size:]))),
                maximum_violation=float(max(0., np.max(values[1:]))))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("field", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(check(args.field), indent=2, allow_nan=False)+"\n")

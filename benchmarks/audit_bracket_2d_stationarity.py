#!/usr/bin/env python3
"""Estimate projected KKT residuals for a saved raw 2D bracket design."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from l_bracket_stress_optimization import density_filter
from l_bracket_stress_reference import LBracket


def evaluate(raw, model, h, objective_scale, bound=31.10341468019609, stress_scale=25.,
             measure="maximum_principal"):
    if (raw.shape != (len(model.origins),) or np.any(~np.isfinite(raw)) or
        np.any(raw < .001) or np.any(raw > 1)):
        raise ValueError("invalid raw design")
    rho = np.minimum(h @ raw, 1.)
    sign = 1 if measure == "maximum_principal" else -1
    metrics, stress, compliance = model.evaluate(rho, measure=measure)
    conservative_ks = metrics["ks"] + sign * np.log(model.sample.sum()) / 2
    constraints = np.array([rho.mean() / .4 - 1,
                            sign * (conservative_ks - bound) / stress_scale])
    gradients = np.column_stack((h.T @ (np.ones(len(raw)) / (len(raw) * .4)),
                                 sign * (h.T @ stress) / stress_scale))
    objective_gradient = (h.T @ compliance) / objective_scale

    def residual(multipliers):
        lagrangian = objective_gradient + gradients @ multipliers
        projected = raw - np.clip(raw - lagrangian, .001, 1.)
        return np.r_[projected, multipliers * constraints]

    fit = least_squares(residual, np.ones(2), bounds=(0., np.inf),
                        ftol=1e-13, xtol=1e-13, gtol=1e-13, max_nfev=2000)
    multipliers = fit.x
    lagrangian = objective_gradient + gradients @ multipliers
    projected = raw - np.clip(raw - lagrangian, .001, 1.)
    return dict(compliance=metrics["compliance"], volume_fraction=float(rho.mean()),
                conservative_ks=float(conservative_ks),
                **{("sampled_maximum" if sign > 0 else "sampled_minimum"):
                   metrics["sampled_maximum" if sign > 0 else "sampled_minimum"]},
                state_residual=metrics["free_residual"], scaled_constraints=constraints.tolist(),
                multipliers=multipliers.tolist(), projected_stationarity_inf=float(abs(projected).max()),
                projected_stationarity_l2=float(np.linalg.norm(projected)),
                complementarity_inf=float(abs(multipliers * constraints).max()),
                multiplier_fit_success=bool(fit.success)), projected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    model = LBracket(20)
    _, h = density_filter(model, 20, 0)
    initial, _, _ = model.evaluate(h @ np.full(len(model.origins), .4), measure="maximum_principal")
    result = {"objective_scale": initial["compliance"],
              "constraint_order": ["volume / 0.4 - 1", "(conservative KS - bound) / 25"],
              "projection_step": 1., "multiplier_method": "nonnegative least squares on projected stationarity and complementarity"}
    residuals = {}
    for backend in ("serial", "cuda"):
        raw = np.array(json.loads((args.directory / f"{backend}-raw.json").read_text())["values"])
        result[backend], residuals[backend] = evaluate(raw, model, h, initial["compliance"])
    with (args.directory / "projected-residuals.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["x_cell", "y_cell", "serial", "cuda"])
        writer.writerows((x, y, residuals["serial"][i], residuals["cuda"][i])
                         for i, (x, y) in enumerate(model.origins))
    (args.directory / "stationarity.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

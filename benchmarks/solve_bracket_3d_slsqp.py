#!/usr/bin/env python3
"""Independently solve the conservative 3D bracket from a saved raw design."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from audit_bracket_2d_stationarity import evaluate as stationarity
from l_bracket_stress_optimization import density_filter
from l_bracket_stress_reference import LBracket


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("design", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--iterations", type=int, default=300)
    parser.add_argument("--mode", choices=("maximum", "minimum"), default="maximum")
    args = parser.parse_args()
    sign, bound, stress_scale = ((1, 148., 147.43696540517863) if args.mode == "maximum"
                                 else (-1, -125.5, 125.09492322994625))
    measure = args.mode + "_principal"
    model = LBracket(20, 2)
    _, h = density_filter(model, 20, 2)
    count = len(model.origins)
    with args.design.open() as stream:
        rows = list(csv.DictReader(stream))
    if [int(row["active_design_index"]) for row in rows] != list(range(count)):
        raise ValueError("invalid design ordering")
    start = np.array([float(row["design_value"]) for row in rows])
    if (start.shape != (count,) or np.any(~np.isfinite(start)) or
        np.any(start < .001) or np.any(start > 1) or args.iterations < 1):
        raise ValueError("invalid starting design or iteration limit")
    initial, _, _ = model.evaluate(h @ np.full(count, .4), measure=measure)
    scale = initial["compliance"]
    shift = np.log(model.sample.sum()) / 2
    volume_gradient = h.T @ np.full(count, 1 / (count * .4))
    last_x, last = None, None

    def evaluate(x):
        nonlocal last_x, last
        if last_x is None or not np.array_equal(x, last_x):
            rho = np.minimum(h @ x, 1.)
            metrics, stress, compliance = model.evaluate(rho, measure=measure)
            last = (metrics["compliance"] / scale, h.T @ compliance / scale,
                    np.array([rho.mean() / .4 - 1,
                              sign * (metrics["ks"] + sign * shift - bound) / stress_scale]),
                    np.array([volume_gradient, sign * (h.T @ stress) / stress_scale]))
            last_x = x.copy()
        return last

    history = []
    def record(x):
        objective, _, constraints, _ = evaluate(x)
        history.append([len(history), objective * scale, *constraints])
        args.output.mkdir(parents=True, exist_ok=True)
        with (args.output / "progress.csv").open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["record", "compliance", "volume_residual", "stress_residual"])
            writer.writerows(history)

    record(start)
    result = minimize(lambda x: evaluate(x)[0], start, jac=lambda x: evaluate(x)[1],
                      method="SLSQP", bounds=[(.001, 1.)] * count,
                      constraints=[dict(type="ineq", fun=lambda x: -evaluate(x)[2],
                                        jac=lambda x: -evaluate(x)[3])],
                      callback=record, options=dict(maxiter=args.iterations, ftol=1e-10))
    diagnostic, _ = stationarity(result.x, model, h, scale, bound, stress_scale, measure)
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / "design.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["active_design_index", "design_value"])
        writer.writerows(enumerate(result.x))
    with (args.output / "history.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["record", "compliance", "volume_residual", "stress_residual"])
        writer.writerows(history)
    summary = dict(success=bool(result.success), status=int(result.status),
                   message=str(result.message), iterations=int(result.nit),
                   objective_scale=scale, diagnostic=diagnostic)
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2)+"\n")
    print(json.dumps(summary, indent=2))
    if not result.success:
        raise SystemExit("SLSQP did not reach its stopping criterion")


if __name__ == "__main__":
    main()

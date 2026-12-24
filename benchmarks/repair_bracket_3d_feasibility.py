#!/usr/bin/env python3
"""Restore a small 3D stress violation along a projected gradient."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from audit_bracket_2d_stationarity import evaluate as stationarity
from l_bracket_stress_optimization import density_filter
from l_bracket_stress_reference import LBracket


def read_design(path, count):
    with path.open() as stream:
        rows = list(csv.DictReader(stream))
    if [int(r["active_design_index"]) for r in rows] != list(range(count)):
        raise ValueError("invalid design ordering")
    values = np.array([float(r["design_value"]) for r in rows])
    if np.any(~np.isfinite(values)) or np.any(values < .001) or np.any(values > 1):
        raise ValueError("invalid design values")
    return values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--mode", choices=("maximum", "minimum"), default="maximum")
    args = parser.parse_args()
    sign, bound, stress_scale = ((1, 148., 147.43696540517863) if args.mode == "maximum"
                                 else (-1, -125.5, 125.09492322994625))
    measure = args.mode + "_principal"
    model = LBracket(20, 2)
    _, h = density_filter(model, 20, 2)
    count = len(model.origins)
    candidate = read_design(args.candidate, count)
    shift = np.log(model.sample.sum()) / 2
    metrics, stress, _ = model.evaluate(np.minimum(h @ candidate, 1.), measure=measure)
    direction = sign * (h.T @ stress)
    volume_gradient = h.T @ np.full(count, 1 / count)

    def projected(step):
        trial = np.clip(candidate - step * direction, .001, 1.)
        if volume_gradient @ trial <= .4:
            return trial
        def volume(multiplier):
            return volume_gradient @ np.clip(candidate - step * direction -
                                             multiplier * volume_gradient, .001, 1.) - .4
        upper = 1.
        while volume(upper) > 0 and upper < 1e12:
            upper *= 2
        multiplier = brentq(volume, 0., upper, xtol=1e-14)
        return np.clip(candidate - step * direction - multiplier * volume_gradient, .001, 1.)

    def constraint(step):
        metrics, _, _ = model.evaluate(np.minimum(h @ projected(step), 1.), measure=measure)
        return sign * (metrics["ks"] + sign * shift - bound) + 1e-5

    if constraint(0) <= 0:
        raise ValueError("expected an infeasible candidate")
    upper = 1e-8
    while constraint(upper) > 0 and upper < 1e6:
        upper *= 2
    step = brentq(constraint, 0., upper, xtol=1e-14)
    raw = projected(step)
    initial, _, _ = model.evaluate(h @ np.full(count, .4), measure=measure)
    diagnostic, _ = stationarity(raw, model, h, initial["compliance"], bound, stress_scale, measure)
    if diagnostic["volume_fraction"] > .4+1e-9 or sign*(diagnostic["conservative_ks"]-bound) > 0:
        raise ValueError("repaired design is infeasible")
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / "design.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["active_design_index", "design_value"])
        writer.writerows(enumerate(raw))
    result = dict(projected_gradient_step=step, maximum_design_change=float(abs(raw-candidate).max()),
                  target_ks=bound-sign*1e-5, diagnostic=diagnostic)
    (args.output / "summary.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

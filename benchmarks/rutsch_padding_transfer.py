#!/usr/bin/env python3
"""Measure padding sensitivity on a transferred, frozen bracket design."""
import argparse
import json
from pathlib import Path

import numpy as np

from rutsch_padding_screen import zero_exterior_filter
from rutsch_separate_volume_reference import SeparateReference


def run(seed, n):
    data = json.loads(seed.read_text())
    if (data["grid"] != 40 or n not in (80, 160) or
            data["stress_case"] != "vertical" or data["displacement_case"] != "horizontal"):
        raise ValueError("requires a 40-grid separate-load seed and a nested target")
    coarse = SeparateReference(40, data["displacement_limit"], stress_limit=data.get("stress_limit", 70.))
    x0 = np.asarray(data["design"])
    if x0.shape != (coarse.p.ns,) or np.any(~np.isfinite(x0)):
        raise ValueError("invalid seed")
    lookup = {tuple(origin): value for origin, value in
              zip(coarse.p.model.origins, x0, strict=True)}
    ref = SeparateReference(n, data["displacement_limit"], stress_limit=data.get("stress_limit", 70.))
    x = np.array([lookup[tuple(origin//(n//40))] for origin in ref.p.model.origins])
    active, _, active_metrics = ref.evaluate(x)
    padded, sums, interior = zero_exterior_filter(ref.p, n)
    ref.p.filter = padded
    ref.cached_x = None
    values, gradients, metrics = ref.evaluate(x)
    direction = np.sin(.37*np.arange(len(x))) * ((x > 1e-4) & (x < 1-1e-4))
    if np.linalg.norm(direction) == 0:
        raise ValueError("no interior direction")
    step = 1e-5
    plus = ref.evaluate(x+step*direction)[0]
    minus = ref.evaluate(x-step*direction)[0]
    fd = (plus-minus)/(2*step)
    error = float(np.max(abs(fd-gradients @ direction)/np.maximum(1., abs(fd))))
    if error > 2e-5:
        raise ValueError(f"directional derivative error {error}")
    return dict(grid=n, seed_grid=40, convention="zero exterior on cell-center lattice",
                interior_cells=int(interior.sum()), min_filter_row_sum=float(sums.min()),
                max_filter_row_sum=float(sums.max()), active_normalized=active_metrics,
                zero_exterior=metrics, active_values=active.tolist(), padded_values=values.tolist(),
                directional_relative_error=error, evaluations=ref.evaluations,
                interpretation="frozen raw design; no optimization or source-padding claim")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=Path)
    parser.add_argument("--grid", type=int, choices=(80, 160), required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.seed, args.grid), indent=2, allow_nan=False)+"\n")

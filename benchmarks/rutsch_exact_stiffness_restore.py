#!/usr/bin/env python3
"""Restore a 40-grid separate-load seed under exact SIMP stiffness."""
import argparse
import json
from pathlib import Path

import numpy as np

from rutsch_separate_volume_reference import SeparateReference


def restore(seed):
    data = json.loads(seed.read_text())
    if data["grid"] != 40 or data["stress_case"] != "vertical" or data["displacement_case"] != "horizontal":
        raise ValueError("requires a 40-grid separate-load seed")
    limit = data["displacement_limit"]
    stress_limit = data.get("stress_limit", 70.)
    ref = SeparateReference(40, limit, stress_limit=stress_limit,
                            stiffness_floor=0., padding="zero_exterior")
    x = np.asarray(data["design"], dtype=float)
    if x.shape != (ref.p.ns,) or np.any(~np.isfinite(x)) or np.any(x < 1e-9) or np.any(x > 1.):
        raise ValueError("invalid seed")
    history = []
    for alpha in (0., 1e-5, 1e-4, .001, .01, .05, .2, 1.):
        trial = x+alpha*(1.-x)
        values, _, metrics = ref.evaluate(trial)
        history.append(dict(solid_fraction=alpha, **metrics))
        if np.all(values[1:] <= -1e-8):
            return dict(grid=40, method="exact_stiffness_solid_restoration",
                        stress_case="vertical", displacement_case="horizontal",
                        displacement_measure="absolute_horizontal", displacement_limit=limit,
                        stress_limit=stress_limit, stiffness_floor=0., padding="zero_exterior",
                        beta=5., ks_parameter=40., ks_feasible=True, seed=str(seed),
                        evaluations=ref.evaluations, restoration_fraction=alpha,
                        history=history, design=trial.tolist(), **metrics)
    raise ValueError("no feasible restoration within the fixed trial list")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(restore(args.seed), indent=2, allow_nan=False)+"\n")

#!/usr/bin/env python3
"""Bounded feasible restoration of a frozen source-grid local-AL design."""
import argparse
import json
from pathlib import Path

import numpy as np

from rutsch_volume_al_pilot import Pilot


def restore(path):
    data = json.loads(path.read_text())
    grid = data["grid"]
    if grid != [200, 200] or data["stiffness_floor"] != 0. or data["padding"] != "zero_exterior":
        raise ValueError("requires exact-stiffness, zero-exterior 200-grid pilot")
    if data["history"][-1]["beta"] != 5.:
        raise ValueError("requires final beta 5")
    pilot = Pilot(200, 0., "zero_exterior")
    x = np.asarray(data["design"], dtype=float)
    if x.shape != (pilot.ns,) or np.any(~np.isfinite(x)) or np.any(x < 1e-9) or np.any(x > 1.):
        raise ValueError("invalid design")
    multipliers = np.zeros(pilot.nstress+pilot.nd)
    penalties = np.ones_like(multipliers)
    history = []

    def evaluate(alpha):
        trial = x+alpha*(1.-x)
        _, g, metrics = pilot.evaluate(trial, 5., multipliers, penalties, False)
        history.append(dict(solid_fraction=alpha, **metrics))
        return trial, bool(np.all(g <= -1e-8))

    best, feasible = evaluate(0.)
    lo, hi = 0., 0.
    if not feasible:
        for hi in (1e-4, .001, .01, .05, .2, 1.):
            best, feasible = evaluate(hi)
            if feasible:
                break
            lo = hi
        if not feasible:
            raise ValueError("no feasible solid anchor")
        for _ in range(12):
            mid = (lo+hi)/2
            trial, feasible = evaluate(mid)
            if feasible:
                hi, best = mid, trial
            else:
                lo = mid
    _, _, metrics = pilot.evaluate(best, 5., multipliers, penalties, False)
    return dict(grid=grid, stiffness_floor=0., padding="zero_exterior",
                method="solid_segment_restoration", seed=str(path),
                restoration_fraction=hi, evaluation_cap=20, evaluations=len(history)+1,
                stop_reason="feasible_restoration", trials=history,
                history=[dict(beta=5., **metrics)], design=best.tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(restore(args.seed), indent=2, allow_nan=False)+"\n")

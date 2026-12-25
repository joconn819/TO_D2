#!/usr/bin/env python3
"""Bounded final-subproblem SDM screen for the source bracket."""
import argparse
import json
from pathlib import Path

import numpy as np

from rutsch_volume_al_pilot import Pilot


def step(x, gradient, delta):
    """Apply the source's projected, normalized step and adaptive move bounds."""
    gradient = gradient.copy()
    gradient[((x >= 1.) & (gradient < 0.)) |
             ((x <= 1e-9) & (gradient > 0.))] = 0.
    norm = np.max(abs(gradient))
    if norm == 0.:
        return x.copy()
    return np.clip(x-gradient/norm, np.maximum(1e-9, x-delta),
                   np.minimum(1., x+delta))


def run(seed, stress_only):
    data = json.loads(seed.read_text())
    if data["grid"] != [200, 200] or data["stiffness_floor"] != 0. or data["padding"] != "zero_exterior":
        raise ValueError("requires an exact-stiffness source-grid seed")
    pilot = Pilot(200, 0., "zero_exterior")
    x = np.asarray(data["design"], dtype=float)
    if x.shape != (pilot.ns,) or np.any(~np.isfinite(x)) or np.any(x < 1e-9) or np.any(x > 1.):
        raise ValueError("invalid seed")
    penalties = np.r_[np.full(pilot.nstress, 1e4/pilot.nstress),
                      np.full(pilot.nd, 1e4/pilot.nd)]
    if stress_only:
        penalties[pilot.nstress:] = 1e-30
    multipliers = np.zeros_like(penalties)
    delta = np.full(pilot.ns, .1)
    previous_step = np.zeros_like(x)
    prior_step = np.zeros_like(x)
    best, best_metrics, history = None, None, []
    evaluations = 0

    def evaluate(y, gradient):
        nonlocal best, best_metrics, evaluations
        if evaluations >= 100:
            raise RuntimeError("evaluation limit")
        evaluations += 1
        if gradient:
            _, grad, g, metrics = pilot.evaluate(y, 5., multipliers, penalties, details=True)
        else:
            _, g, metrics = pilot.evaluate(y, 5., multipliers, penalties, False)
            grad = None
        selected = g[:pilot.nstress] if stress_only else g
        if np.max(selected) <= 0. and (best is None or metrics["volume"] < best_metrics["volume"]):
            best, best_metrics = y.copy(), metrics.copy()
            history.append(dict(beta=5., evaluation=evaluations, **metrics))
        return grad, g

    for iteration in range(80):
        gradient, g = evaluate(x, True)
        if iteration and iteration % 20 == 0:
            multipliers = np.maximum(0., multipliers+penalties*g)
            if stress_only:
                multipliers[pilot.nstress:] = 0.
            gradient, _ = evaluate(x, True)
            # Count the extra subproblem evaluations against the same cap.
            if evaluations >= 85:
                break
        if iteration > 1:
            delta = np.where(previous_step*prior_step < 0.,
                             np.maximum(.7*delta, .001), np.minimum(1.1*delta, .142))
        updated = step(x, gradient, delta)
        prior_step, previous_step = previous_step, updated-x
        x = updated
    candidate = x.copy()
    _, g = evaluate(np.ones_like(x), False)
    selected = g[:pilot.nstress] if stress_only else g
    if np.max(selected) <= 0.:
        low, high = 0., 1.
        while evaluations < 100:
            alpha = (low+high)/2
            _, g = evaluate(candidate+alpha*(1.-candidate), False)
            selected = g[:pilot.nstress] if stress_only else g
            if np.max(selected) <= 0.:
                high = alpha
            else:
                low = alpha
    if best is None:
        raise ValueError("no feasible iterate")
    return dict(grid=[200, 200], stiffness_floor=0., padding="zero_exterior",
                method="local_al_final_subproblem_sdm",
                constrained_families=["stress"] if stress_only else ["stress", "displacement"],
                evaluation_cap=100, evaluations=evaluations, stop_reason="evaluation_limit",
                seed=str(seed), history=history, design=best.tolist(), **best_metrics)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=Path)
    parser.add_argument("--stress-only", action="store_true")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.seed, args.stress_only), indent=2, allow_nan=False)+"\n")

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



def source_schedule(stage):
    """Appendix A continuation, reaching the final subproblem at stage 49."""
    fraction = min(1., stage*20./980.)
    return .1*(5./.1)**fraction, .01*(1e4/.01)**fraction


def run_continuation(stress_only, padding="zero_exterior"):
    pilot = Pilot(200, 0., padding)
    x = np.ones(pilot.ns)
    multipliers = np.zeros(pilot.nstress+pilot.nd)
    delta = np.full(pilot.ns, .1)
    previous_step = np.zeros_like(x)
    prior_step = np.zeros_like(x)
    history = []
    evaluations = 0
    completed = 0
    beta, penalty = source_schedule(0)
    penalties = np.r_[np.full(pilot.nstress, penalty/pilot.nstress),
                      np.full(pilot.nd, penalty/pilot.nd)]
    if stress_only:
        penalties[pilot.nstress:] = 1e-30
    for iteration in range(100):
        if evaluations >= 99:
            break
        if iteration and iteration % 20 == 0:
            if evaluations >= 98:
                break
            _, g, _ = pilot.evaluate(x, beta, multipliers, penalties, False)
            evaluations += 1
            multipliers = np.maximum(0., multipliers+penalties*g)
            if stress_only:
                multipliers[pilot.nstress:] = 0.
            beta, penalty = source_schedule(iteration//20)
            penalties = np.r_[np.full(pilot.nstress, penalty/pilot.nstress),
                              np.full(pilot.nd, penalty/pilot.nd)]
            if stress_only:
                penalties[pilot.nstress:] = 1e-30
        _, gradient = pilot.evaluate(x, beta, multipliers, penalties)
        evaluations += 1
        if iteration > 1:
            delta = np.where(previous_step*prior_step < 0.,
                             np.maximum(.7*delta, .001), np.minimum(1.1*delta, .142))
        updated = step(x, gradient, delta)
        prior_step, previous_step = previous_step, updated-x
        x = updated
        completed += 1
        if iteration % 20 == 19 and evaluations < 98:
            _, _, metrics = pilot.evaluate(x, beta, multipliers, penalties, False)
            evaluations += 1
            history.append(dict(update=completed, beta=beta, penalty=penalty, **metrics))
    _, _, metrics = pilot.evaluate(x, beta, multipliers, penalties, False)
    evaluations += 1
    history.append(dict(update=completed, beta=beta, penalty=penalty, **metrics))
    return dict(grid=[200, 200], stiffness_floor=0., padding=padding,
                method="local_al_continuation_sdm", constrained_families=(
                    ["stress"] if stress_only else ["stress", "displacement"]),
                evaluation_cap=100, evaluations=evaluations, stop_reason="evaluation_limit",
                source_final_stage=49, history=history, design=x.tolist(), **metrics)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=Path, nargs="?")
    parser.add_argument("--continuation", action="store_true")
    parser.add_argument("--padding", choices=("active", "zero_exterior"), default="zero_exterior")
    parser.add_argument("--stress-only", action="store_true")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.continuation == (args.seed is not None):
        parser.error("choose either a seed or --continuation")
    if not args.continuation and args.padding != "zero_exterior":
        parser.error("--padding applies to the uniform-start continuation")
    result = run_continuation(args.stress_only, args.padding) if args.continuation else run(args.seed, args.stress_only)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")

#!/usr/bin/env python3
"""Bounded source-schedule SDM screen with the physical-density floor from A10."""
import argparse
import json
from pathlib import Path

import numpy as np

from rutsch_volume_al_pilot import Pilot

PHYSICAL_MINIMUM = 1e-9


def design_minimum(beta):
    """Inverse of the source Heaviside projection at the physical floor."""
    if not np.isfinite(beta) or beta <= 0:
        raise ValueError("positive finite beta required")
    t = np.tanh(beta/2)
    return float(.5 + np.arctanh(-t + PHYSICAL_MINIMUM*(2*t))/beta)


class SourceProjectionPilot(Pilot):
    def __init__(self, grid):
        # Active normalization preserves constant fields and the physical floor.
        super().__init__(grid, stiffness_floor=0., padding="active")

    def project(self, filtered, beta):
        denominator = 2*np.tanh(beta/2)
        t = np.tanh(beta*(filtered-.5))
        rho = (np.tanh(beta/2)+t)/denominator
        return rho, beta*(1-t*t)/denominator


def run(grid, subproblems=4):
    if not 1 <= subproblems <= 4:
        raise ValueError("screen permits at most four 20-step subproblems")
    pilot = SourceProjectionPilot(grid)
    x = np.ones(pilot.ns)
    previous = np.zeros(pilot.ns)
    before_previous = np.zeros(pilot.ns)
    move = np.full(pilot.ns, .1)
    multipliers = np.zeros(pilot.nstress+pilot.nd)
    history = []
    evaluations = 0
    for sub in range(subproblems):
        # Appendix A.8–A.9 use 20/(1000-20) for each subproblem.
        fraction = min(1., sub*20/980)
        beta = .1*(5./.1)**fraction
        penalty = .01*(1e4/.01)**fraction
        lower = design_minimum(beta)
        x = np.maximum(x, lower)
        weights = np.r_[np.full(pilot.nstress, penalty/pilot.nstress),
                        np.full(pilot.nd, penalty/pilot.nd)]
        for step in range(20):
            _, gradient = pilot.evaluate(x, beta, multipliers, weights)
            evaluations += 1
            gradient = np.array(gradient, copy=True)
            gradient[((x >= 1.) & (gradient < 0.)) |
                     ((x <= lower) & (gradient > 0.))] = 0.
            if evaluations > 2:
                product = previous*before_previous
                move = np.where(product < 0., np.maximum(.7*move, .001),
                                np.where(product > 0., np.minimum(1.1*move, .1), move))
            norm = np.max(abs(gradient))
            updated = x if norm == 0. else np.clip(
                x+np.clip(-gradient/norm, -move, move), lower, 1.)
            before_previous, previous = previous, updated-x
            x = updated
        _, g, metrics = pilot.evaluate(x, beta, multipliers, weights, False)
        evaluations += 1
        multipliers = np.maximum(0., multipliers+weights*g)
        history.append(dict(subproblem=sub+1, beta=beta, penalty=penalty,
                            design_minimum=lower, **metrics))
    return dict(grid=[grid, grid], padding="active", method="source_schedule_sdm_screen",
                physical_minimum=PHYSICAL_MINIMUM, evaluation_count=evaluations,
                stop_reason="screen_budget", history=history)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", type=int, choices=(20, 40, 200), default=20)
    parser.add_argument("--subproblems", type=int, default=4)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.grid, args.subproblems), indent=2,
                                      allow_nan=False)+"\n")

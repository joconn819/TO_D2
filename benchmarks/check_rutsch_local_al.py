#!/usr/bin/env python3
"""Check local source-bracket AL derivatives at the final projection."""
import argparse
import json
from pathlib import Path

import numpy as np

from rutsch_volume_al_pilot import Pilot


def check(n):
    pilot = Pilot(n, 0., "zero_exterior")
    x = .65+.03*np.sin(np.arange(pilot.ns)*.3)
    direction = np.cos(np.arange(pilot.ns)*.4)
    multipliers = np.full(pilot.nstress+pilot.nd, .001/pilot.nstress)
    penalties = np.r_[np.full(pilot.nstress, 100./pilot.nstress),
                      np.full(pilot.nd, 100./pilot.nd)]
    _, gradient = pilot.evaluate(x, 5., multipliers, penalties)
    analytic = float(gradient @ direction)
    errors = []
    for step in (1e-4, 3e-5):
        plus = pilot.evaluate(x+step*direction, 5., multipliers, penalties, False)[0]
        minus = pilot.evaluate(x-step*direction, 5., multipliers, penalties, False)[0]
        fd = (plus-minus)/(2*step)
        errors.append(abs(fd-analytic)/max(abs(fd), abs(analytic), 1e-12))
    if max(errors) > 2e-5:
        raise ValueError(f"local AL derivative mismatch on {n}: {errors}")
    return dict(grid=n, beta=5., analytic=analytic, relative_errors=errors)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps([check(n) for n in (40, 200)], indent=2)+"\n")

#!/usr/bin/env python3
"""Screen a load/support-aware exterior padding convention on the L grid.

The convention is an explicit hypothesis, not a reconstruction of source code.
"""
import argparse
import json
from pathlib import Path

import numpy as np

from rutsch_padding_screen import zero_exterior_filter
from rutsch_volume_al_pilot import Pilot


def segment_distance(points, a, b):
    a, b = np.asarray(a), np.asarray(b)
    t = np.clip(((points-a) @ (b-a))/((b-a) @ (b-a)), 0., 1.)
    return np.linalg.norm(points-(a+t[:, None]*(b-a)), axis=1)


def run(n):
    pilot = Pilot(n, 0., "active")
    matrix, _, _ = zero_exterior_filter(pilot, n)
    origins = np.asarray(pilot.model.origins, dtype=int)
    centers = (origins+.5)/n
    active = set(map(tuple, origins))
    radius = .015
    reach = int(np.ceil(radius*n))
    offsets = np.array([(i, j) for i in range(-reach, reach+1)
                        for j in range(-reach, reach+1)])
    weights = np.maximum(0., radius-np.linalg.norm(offsets/n, axis=1))
    total = weights.sum()
    offset = np.zeros(pilot.ns)
    # Exterior solid is restricted to a radius-wide neighborhood of the
    # supported top edge and loaded inner-edge segment.
    for delta, weight in zip(offsets, weights, strict=True):
        if weight == 0.:
            continue
        neighbors = origins+delta
        exterior = np.fromiter((tuple(p) not in active for p in neighbors),
                               dtype=bool, count=len(neighbors))
        points = (neighbors+.5)/n
        solid = ((segment_distance(points, (0., 1.), (.4, 1.)) <= radius) |
                 (segment_distance(points, (.95, .4), (1., .4)) <= radius))
        offset += (weight/total)*(exterior & solid)
    filtered_ones = matrix @ np.ones(pilot.ns)+offset
    if np.any(filtered_ones > 1.+1e-12) or np.any(offset < 0.):
        raise ValueError("invalid padded filter")
    def projection(x):
        t = np.tanh(.1*(matrix @ x+offset-.5))
        return 1e-9+(1.-1e-9)*(np.tanh(.05)+t)/(2*np.tanh(.05))
    x = .6+.03*np.sin(np.arange(pilot.ns)*.31)
    direction = np.cos(np.arange(pilot.ns)*.37)
    t = np.tanh(.1*(matrix @ x+offset-.5))
    derivative = (1.-1e-9)*.1*(1-t*t)/(2*np.tanh(.05))
    h = 1e-5
    fd = (projection(x+h*direction)-projection(x-h*direction))/(2*h)
    error = float(np.max(abs(fd-derivative*(matrix @ direction))))
    if error > 1e-8:
        raise ValueError(f"projection derivative mismatch {error}")
    initial = projection(np.ones(pilot.ns))
    return dict(grid=n, active_cells=pilot.ns, padding="solid near support/load, void elsewhere",
                radius=radius, initial_min=float(initial.min()), initial_mean=float(initial.mean()),
                initial_max=float(initial.max()), cells_with_solid_padding=int(np.count_nonzero(offset)),
                derivative_max_absolute_error=error)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", type=int, choices=(20, 40, 80, 160, 200), required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.grid), indent=2, allow_nan=False)+"\n")

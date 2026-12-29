#!/usr/bin/env python3
"""Check source-projection volume and selected local constraint derivatives."""
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"benchmarks"))
from rutsch_local_linearization import linearize
from rutsch_source_projection_sdm import SourceProjectionPilot


def main():
    pilot = SourceProjectionPilot(20)
    x = .65+.02*np.sin(np.arange(pilot.ns))
    direction = np.cos(np.arange(pilot.ns)*.7)
    zero = np.zeros(pilot.nstress+pilot.nd)
    weights = np.ones_like(zero)
    volume_gradient, jac, selected, _ = linearize(pilot, x, 10.)
    _, base, _ = pilot.evaluate(x, 5., zero, weights, False)
    indices = np.argmin(abs(base[:, None]-selected[None, :]), axis=0)
    assert np.max(abs(base[indices]-selected)) < 1e-10
    h = 1e-6
    _, plus, _ = pilot.evaluate(x+h*direction, 5., zero, weights, False)
    _, minus, _ = pilot.evaluate(x-h*direction, 5., zero, weights, False)
    finite = (plus[indices]-minus[indices])/(2*h)
    error = np.max(abs(jac @ direction-finite)/np.maximum(1., abs(finite)))
    assert error < 1e-4, error
    volume = lambda y: pilot.project(pilot.filter @ y+pilot.filter_offset, 5.)[0].mean()
    error = abs(volume_gradient @ direction-(volume(x+h*direction)-volume(x-h*direction))/(2*h))
    assert error < 1e-7, error


if __name__ == "__main__":
    main()

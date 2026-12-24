#!/usr/bin/env python3
"""Analytical and adjoint checks for the bounded finite-volume heat reference."""

from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks"))
from burger_dirker_meyer_heat_fvm import Cube, project


def main():
    for n in (10, 20):
        problem = Cube(n, sink_width=1.)
        value, _, diagnostics = problem.evaluate(np.zeros(n**3), 2.)
        # Cell-centered FV solution for uniform source and a full-face sink.
        assert abs(value-(1/3+1/(6*n*n))) < 1e-9
        assert diagnostics["relative_balance"] < 1e-9
        problem = Cube(n)
        rng = np.random.default_rng(42)
        theta = rng.uniform(.1, .4, n**3)
        direction = rng.normal(size=n**3)
        direction /= np.linalg.norm(direction)
        _, gradient, _ = problem.evaluate(theta, 2.3)
        h = 1e-5
        fd = (problem.evaluate(theta+h*direction, 2.3)[0] -
              problem.evaluate(theta-h*direction, 2.3)[0])/(2*h)
        assert abs(fd-gradient @ direction)/max(abs(fd), 1e-12) < 1e-5
        projected = project(theta, .1)
        assert projected.min() >= 0 and projected.max() <= 1
        assert projected.mean() <= .1+1e-14
    print("Finite-volume analytical and adjoint checks passed")


if __name__ == "__main__":
    main()

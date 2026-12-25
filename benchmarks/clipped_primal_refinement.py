#!/usr/bin/env python3
"""Nested Q1 lower bound using independent sparse CG on the frozen prism."""
import argparse
import json
from pathlib import Path

import numpy as np

from clipped_traction_bound import ROOT, read_vtu_density_3d
from elasticity_3d_q1_reference import solve


def run(factor):
    path = ROOT/"docs/assets/data/prismatic-cantilever-20261216/prismatic-cantilever-3d-12.vtu"
    density = np.asarray(read_vtu_density_3d(path).density)
    if factor not in (2, 4):
        raise ValueError("only the measured two- and four-fold refinements are supported")
    for axis in range(3):
        density = density.repeat(factor, axis=axis)
    nz, ny, nx = density.shape
    case = dict(mesh=dict(nx=nx, ny=ny, nz=nz, width=2., height=1., depth=1.),
                material=dict(young_modulus=1., poisson_ratio=.3),
                optimization=dict(penalty=3., minimum_stiffness_ratio=.001),
                load=dict(vertical_traction=-1., patch=dict(center_y=.5, width_y=.2,
                                                          center_z=.5, width_z=.2)))
    result = solve(case, density, relative_tolerance=5e-11, maximum_iterations=3000)
    if (result["relative_free_residual"] > 1e-8 or
            result["relative_force_imbalance"] > 1e-8 or
            result["relative_moment_imbalance"] > 1e-8 or
            abs(result["applied_force_xyz"][1]+.04) > 1e-12):
        raise ValueError("refined state failed equilibrium or load checks")
    return dict(refinement_factor=factor, cells_xyz=[nx, ny, nz], **result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--factor", type=int, choices=(2, 4), required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.factor), indent=2, allow_nan=False)+"\n")

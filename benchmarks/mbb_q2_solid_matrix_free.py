#!/usr/bin/env python3
"""Matrix-free Q2 plane-stress reanalysis of the frozen half-MBB solid."""

import argparse
import hashlib
import json
from pathlib import Path
import resource
import time

import numpy as np
from scipy.sparse.linalg import LinearOperator, cg

from mbb_q2_reference import _element_stiffness

ROOT = Path(__file__).resolve().parents[1]
PROFILE = (ROOT / "docs/assets/data/mbb-threshold-solid-60x20/"
           "q1-design-q2-level2-solid/profile.json")


def solve(profile, level, tolerance=1e-9, maximum_iterations=40000):
    if (profile["format"] != "TO_D2_MBB_PLANAR_PROFILE" or
            profile["mesh_dimensions"] != [60, 20] or
            profile["dimensions"] != [3.0, 1.0] or
            not 0 <= level <= 4):
        raise ValueError("expected the canonical half-MBB profile and level 0–4")
    coarse = np.asarray(profile["mask"], dtype=np.int8)
    if coarse.shape != (20, 60) or not np.all((coarse == 0) | (coarse == 1)):
        raise ValueError("invalid cell mask")
    factor = 1 << level
    mask = np.repeat(np.repeat(coarse, factor, axis=0), factor, axis=1)
    ny, nx = mask.shape
    stiffness = _element_stiffness(3./nx, 1./ny, 1., .3, 1.)
    shape = (2*ny+1, 2*nx+1, 2)
    slices = [(slice(sy, sy+2*ny, 2), slice(sx, sx+2*nx, 2))
              for sx in range(3) for sy in range(3)]
    diagonal = np.zeros(shape)
    for node, (ys, xs) in enumerate(slices):
        diagonal[ys, xs, :] += mask[:, :, None] * np.diag(stiffness)[2*node:2*node+2]
    fixed = diagonal <= 0
    fixed[:, 0, 0] = True
    fixed[-1, -1, 1] = True
    if fixed[0, 0, 1]:
        raise ValueError("loaded corner is absent from solid")
    inverse_diagonal = np.zeros(shape)
    inverse_diagonal[~fixed] = 1./diagonal[~fixed]
    inverse_diagonal[fixed] = 1.
    local = np.empty((ny, nx, 18))

    def raw_action(vector):
        field = vector.reshape(shape)
        for node, (ys, xs) in enumerate(slices):
            local[:, :, 2*node:2*node+2] = field[ys, xs, :]
        forces = (local @ stiffness.T) * mask[:, :, None]
        result = np.zeros(shape)
        for node, (ys, xs) in enumerate(slices):
            result[ys, xs, :] += forces[:, :, 2*node:2*node+2]
        return result

    def action(vector):
        field = vector.reshape(shape).copy()
        field[fixed] = 0.
        result = raw_action(field)
        result[fixed] = vector.reshape(shape)[fixed]
        return result.ravel()

    size = int(np.prod(shape))
    operator = LinearOperator((size, size), matvec=action, dtype=np.float64)
    preconditioner = LinearOperator((size, size),
        matvec=lambda v: v*inverse_diagonal.ravel(), dtype=np.float64)
    rhs = np.zeros(shape)
    rhs[0, 0, 1] = -1.
    iterations = 0

    def count_iteration(_):
        nonlocal iterations
        iterations += 1

    start = time.monotonic()
    displacement, status = cg(operator, rhs.ravel(), M=preconditioner,
        rtol=tolerance, atol=0., maxiter=maximum_iterations, callback=count_iteration)
    if status:
        raise ArithmeticError(f"CG did not converge, status {status}")
    residual = raw_action(displacement) - rhs
    free_residual = float(np.linalg.norm(residual[~fixed]))
    vertical_reaction = float(residual[:, :, 1][fixed[:, :, 1]].sum())
    result = dict(level=level, subdivisions=[nx, ny], total_grid_dofs=size,
        active_dofs=int(np.count_nonzero(~(diagonal <= 0))),
        compliance=float(rhs.ravel() @ displacement), cg_iterations=iterations,
        requested_relative_tolerance=tolerance, maximum_iterations=maximum_iterations,
        relative_free_residual=free_residual,
        relative_vertical_force_imbalance=abs(vertical_reaction-1.),
        seconds=time.monotonic()-start,
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    if free_residual > 1e-8 or result["relative_vertical_force_imbalance"] > 1e-7:
        raise ArithmeticError(f"equilibrium check failed: {result}")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--level", type=int, required=True, choices=range(5))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    data = PROFILE.read_bytes()
    result = solve(json.loads(data), args.level)
    result["profile_sha256"] = hashlib.sha256(data).hexdigest()
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

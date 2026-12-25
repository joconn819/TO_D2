#!/usr/bin/env python3
"""Screen unpreconditioned CG with a one-time coarse initial guess."""
import argparse
import json
from pathlib import Path
import time

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import cg, splu, spsolve

from check_large_spectral_elasticity import prolongation
from multiload_cantilever_reference import _element_stiffness, read_density_vtu


def patch_initial_guess(a, f, coarse_factor, prolong, nx, ny, sweeps, block=64, overlap=8):
    """Build a bounded one-time overlapping-patch guess, then discard local solves."""
    free_global = np.flatnonzero(np.repeat(np.arange((nx+1)*(ny+1)) % (nx+1) != 0, 2))
    node = free_global//2
    ix, iy = node % (nx+1), node//(nx+1)
    patches = []
    coverage = np.zeros(len(f))
    for y in range(0, ny, block):
        for x in range(0, nx, block):
            ids = np.flatnonzero((ix >= max(1, x-overlap)) &
                                 (ix <= min(nx, x+block+overlap)) &
                                 (iy >= max(0, y-overlap)) &
                                 (iy <= min(ny, y+block+overlap)))
            if len(ids):
                patches.append(ids)
                coverage[ids] += 1
    if np.any(coverage == 0):
        raise ValueError("uncovered free DoF")
    u = prolong @ coarse_factor.solve(prolong.T @ f)
    for _ in range(sweeps):
        residual = f-a @ u
        correction = np.zeros_like(f)
        for ids in patches:
            # Keep only one local factor resident under the 4 GiB cap.
            factor = splu(a[ids][:, ids].tocsc())
            correction[ids] += factor.solve(residual[ids])
            del factor
        u += .7*correction/coverage
        u += prolong @ coarse_factor.solve(prolong.T @ (f-a @ u))
    return u


def study(nx, ny, density_path=None, schwarz_sweeps=0, block=64, overlap=8):
    dx, dy = 2./nx, 1./ny
    unit = _element_stiffness(dx, dy, 1., .3)
    i, j = np.meshgrid(np.arange(nx), np.arange(ny))
    n = (j*(nx+1)+i).ravel()
    nodes = np.column_stack((n, n+1, n+nx+1, n+nx+2))
    dofs = (2*nodes[:, :, None]+np.arange(2)).reshape(-1, 8)
    size = 2*(nx+1)*(ny+1)
    rho = (read_density_vtu(density_path, dict(mesh=dict(nx=nx, ny=ny, width=2., height=1.)))
           if density_path else np.full((ny, nx), .4))
    modulus = .001+.999*rho.ravel()**3
    matrix = coo_matrix(((modulus[:, None, None]*unit).ravel(),
                         (np.repeat(dofs, 8, axis=1).ravel(),
                          np.tile(dofs, (1, 8)).ravel())), shape=(size, size)).tocsr()
    rhs = np.zeros(size)
    for row in range(ny):
        low, high = max(row*dy, .4), min((row+1)*dy, .6)
        if high <= low:
            continue
        top = (high-low)*((low+high)/2-row*dy)/dy
        rhs[2*(row*(nx+1)+nx)+1] -= high-low-top
        rhs[2*((row+1)*(nx+1)+nx)+1] -= top
    free = np.flatnonzero(np.repeat(np.arange((nx+1)*(ny+1)) % (nx+1) != 0, 2))
    a, f = matrix[free][:, free].tocsr(), rhs[free]
    del matrix, dofs, nodes, n, i, j, modulus
    results = {}
    modes = ("coarse_q1", "coarse_patch") if schwarz_sweeps else ("zero", "coarse_q1")
    for mode in modes:
        start = time.perf_counter()
        guess = None
        if mode in ("coarse_q1", "coarse_patch"):
            p = prolongation(nx//2, ny//2)
            coarse = (p.T @ a @ p).tocsc()
            if mode == "coarse_patch":
                guess = patch_initial_guess(a, f, splu(coarse), p, nx, ny, schwarz_sweeps, block, overlap)
            else:
                guess = p @ spsolve(coarse, p.T @ f)
        initial_residual = float(np.linalg.norm(a @ guess-f)/np.linalg.norm(f)) if guess is not None else 1.
        setup = time.perf_counter()-start
        iterations = 0
        def callback(_):
            nonlocal iterations
            iterations += 1
        u, info = cg(a, f, x0=guess, rtol=1e-8, atol=0., maxiter=3000, callback=callback)
        residual = float(np.linalg.norm(a @ u-f)/np.linalg.norm(f))
        results[mode] = dict(iterations=iterations, converged=info == 0,
                             initial_relative_residual=initial_residual,
                             relative_true_residual=residual, setup_seconds=setup,
                             total_seconds=time.perf_counter()-start, compliance=float(f @ u))
    return dict(grid=[nx, ny], maximum_iterations=3000, relative_tolerance=1e-8,
                patch_sweeps=schwarz_sweeps, patch_block=block, patch_overlap=overlap, patch_relaxation=.7,
                density_source=str(density_path) if density_path else "uniform 0.4", results=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nx", type=int, default=512)
    parser.add_argument("--ny", type=int, default=256)
    parser.add_argument("--density-vtu", type=Path)
    parser.add_argument("--schwarz-sweeps", type=int, choices=(0, 1, 2, 4, 8, 12, 16), default=0)
    parser.add_argument("--patch-size", choices=("64", "128"), default="64")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if (args.nx < 2 or args.ny < 2 or args.nx % 2 or args.ny % 2 or
            args.nx*args.ny > 131072):
        parser.error("grid dimensions must be positive even numbers, at most 131072 cells")
    args.output.write_text(json.dumps(study(args.nx, args.ny, args.density_vtu, args.schwarz_sweeps,
                                           int(args.patch_size), int(args.patch_size)//8), indent=2, allow_nan=False)+"\n")

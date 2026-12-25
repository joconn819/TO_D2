#!/usr/bin/env python3
"""Independent sparse Q1 audit of fixed square center-sink heat designs."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

from check_large_spectral_elasticity import check


def heat_state(case, rho):
    if (case["physics"] != "heat" or case.get("benchmark") != "uniform_square_center_sink"
            or case["mesh"]["width"] != 1. or case["mesh"]["height"] != 1.
            or case["material"]["thermal_conductivity"] != 1.
            or case["load"]["heat_source"] != 1.
            or case["load"]["sink"] != {"center_y": .5, "width_y": .05}):
        raise ValueError("requires the unit-square uniform-source center-sink case")
    nx, ny = case["mesh"]["nx"], case["mesh"]["ny"]
    dx, dy = 1./nx, 1./ny
    opt = case["optimization"]
    floor, penalty = opt.get("minimum_conductivity_ratio", .001), opt["penalty"]
    mass = np.array([[2., 1.], [1., 2.]])/6
    stiff = np.array([[1., -1.], [-1., 1.]])
    unit = np.kron(mass*dy, stiff/dx) + np.kron(stiff/dy, mass*dx)
    i, j = np.meshgrid(np.arange(nx), np.arange(ny))
    n = (j*(nx+1)+i).ravel()
    nodes = np.column_stack((n, n+1, n+nx+1, n+nx+2))
    conductivity = floor+(1.-floor)*rho.ravel()**penalty
    size = (nx+1)*(ny+1)
    matrix = coo_matrix(((conductivity[:, None, None]*unit).ravel(),
                         (np.repeat(nodes, 4, axis=1).ravel(),
                          np.tile(nodes, (1, 4)).ravel())), shape=(size, size)).tocsr()
    rhs = np.bincount(nodes.ravel(), weights=np.full(nodes.size, dx*dy/4), minlength=size)
    selected = np.flatnonzero((np.arange(ny)+.5)*dy >= .475)
    selected = selected[(selected+.5)*dy <= .525]
    if not selected.size:
        selected = np.array([min(ny-1, ny//2)])
    sink = np.unique(np.r_[selected*(nx+1), (selected+1)*(nx+1)])
    free = np.setdiff1d(np.arange(size), sink)
    u = np.zeros(size)
    u[free] = spsolve(matrix[free][:, free], rhs[free])
    residual = np.linalg.norm((matrix @ u-rhs)[free])/np.linalg.norm(rhs[free])
    if not np.isfinite(residual) or residual > 1e-9:
        raise ValueError(f"independent true residual {residual}")
    local = u[nodes]
    energy = np.einsum("bi,ij,bj->b", local, unit, local)
    gradient = -(1.-floor)*penalty*rho.ravel()**(penalty-1)*energy
    # Direct sparse solve has no CG iteration or multigrid level count.
    return float(rhs @ u), gradient.reshape(ny, nx), residual, 0, 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--case", type=Path, required=True)
    parser.add_argument("--check-derivative", action="store_true")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(check(args.directory, args.case, args.check_derivative,
                                            state_solver=heat_state), indent=2, allow_nan=False)+"\n")

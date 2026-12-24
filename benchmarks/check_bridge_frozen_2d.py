#!/usr/bin/env python3
"""Verify load, support and frozen-density equilibrium for the 2D bridge."""

import argparse
import csv
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.spatial import cKDTree

from displacement_constraint_reference import _unit_element_stiffness


def reference(case, design, refinement):
    mesh = case["mesh"]
    nx, ny = mesh["nx"], mesh["ny"]
    if (nx, ny) != (40, 8) or refinement not in (1, 2):
        raise ValueError("reference is bounded to the 40×8 bridge and one subdivision")
    width, height = mesh["width"], mesh["height"]
    roles = np.asarray(mesh["roles"])
    active = roles == 0
    j, i = np.indices((ny, nx))
    centers = np.stack(((i.ravel()+.5)*width/nx, (j.ravel()+.5)*height/ny), axis=1)[active]
    radius = case["optimization"]["filter_radius"]
    tree = cKDTree(centers)
    distances = tree.sparse_distance_matrix(tree, radius, output_type="coo_matrix")
    weights = coo_matrix((radius-distances.data, (distances.row, distances.col)),
                         shape=distances.shape).tocsr()
    rho = np.where(roles == 1, 1., 0.)
    rho[active] = (weights @ design) / np.asarray(weights.sum(axis=1)).ravel()
    fx, fy = nx*refinement, ny*refinement
    fine = rho.reshape(ny, nx).repeat(refinement, 0).repeat(refinement, 1)
    hx, hy = width/fx, height/fy
    ke = _unit_element_stiffness(hx, hy, case["material"]["poisson_ratio"])
    j, i = np.indices((fy, fx))
    n = j.ravel()*(fx+1)+i.ravel()
    nodes = np.stack((n, n+1, n+fx+2, n+fx+1), axis=1)
    dofs = (2*nodes[:, :, None]+np.arange(2)).reshape(-1, 8)
    mat = case["material"]
    modulus = mat["void_modulus"] + (mat["young_modulus"]-mat["void_modulus"])*fine.ravel()**3
    size = 2*(fx+1)*(fy+1)
    matrix = coo_matrix(((modulus[:, None, None]*ke).ravel(),
                         (np.repeat(dofs, 8, axis=1).ravel(),
                          np.tile(dofs, (1, 8)).ravel())), shape=(size, size)).tocsr()
    jj, ii = np.indices((fy+1, fx+1))
    xy = np.stack((ii.ravel()*hx, jj.ravel()*hy), axis=1)
    support = (xy[:, 1] == 0) & ((xy[:, 0] <= .25+1e-12) |
                                  (xy[:, 0] >= width-.25-1e-12))
    fixed = (2*np.flatnonzero(support)[:, None]+np.arange(2)).ravel()
    free = np.setdiff1d(np.arange(size), fixed)
    force = np.zeros(size)
    top = np.arange(fy*(fx+1), (fy+1)*(fx+1))
    traction = case["load"]["vertical_traction"]
    force[2*top+1] = traction*hx
    force[2*top[[0, -1]]+1] *= .5
    u = np.zeros(size)
    u[free] = spsolve(matrix[free][:, free], force[free])
    residual = matrix @ u-force
    reaction = np.zeros(size)
    reaction[fixed] = residual[fixed]

    def moment(vector):
        f = vector.reshape(-1, 2)
        return float(np.sum(xy[:, 0]*f[:, 1]-xy[:, 1]*f[:, 0]))

    total = force+reaction
    result = dict(compliance=float(force @ u), applied_force=force.reshape(-1, 2).sum(0).tolist(),
                  applied_moment=moment(force), force_imbalance=float(
                      np.linalg.norm(total.reshape(-1, 2).sum(0))),
                  moment_imbalance=abs(moment(total)),
                  free_residual=float(np.linalg.norm(residual[free])/np.linalg.norm(force)))
    assert abs(result["applied_force"][1]-traction*width) < 1e-12
    assert abs(result["applied_moment"]-traction*width**2/2) < 1e-12
    assert max(result[k] for k in ("force_imbalance", "moment_imbalance", "free_residual")) < 1e-8
    return result, rho


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=Path, required=True)
    parser.add_argument("--design", type=Path, required=True)
    parser.add_argument("--executable", type=Path, required=True)
    args = parser.parse_args()
    case = json.loads(args.case.read_text())
    assert case["load"]["clamp"] == "bottom_ends"
    with args.design.open() as stream:
        design = np.array([float(r["design_value"]) for r in csv.DictReader(stream)])
    results = []
    for refinement, policy in ((1, "coarse"), (2, "uniform")):
        request = dict(case["mesh"], **case["material"], bridge_support=True,
                       vertical_traction=case["load"]["vertical_traction"],
                       filter_radius=case["optimization"]["filter_radius"],
                       design=design.tolist(), policy=policy)
        with tempfile.NamedTemporaryFile(mode="w", suffix=".json") as stream:
            json.dump(request, stream)
            stream.flush()
            native = json.loads(subprocess.check_output([
                str(args.executable.resolve()), "--local-elasticity-transfer", stream.name], text=True))
        result, density = reference(case, design, refinement)
        result["relative_native_gap"] = abs(result["compliance"]-native["compliance"])/result["compliance"]
        result["density_gap"] = float(np.max(abs(density-native["physical_density"])))
        assert result["relative_native_gap"] < 1e-8 and result["density_gap"] < 1e-10
        results.append(result)
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()

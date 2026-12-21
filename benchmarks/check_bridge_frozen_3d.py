#!/usr/bin/env python3
"""Check a frozen native bridge-slab design on two Q1 analysis meshes."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree

from elasticity_3d_q1_reference import _CORNERS, _element_stiffness


def reference(case, design, refinement):
    mesh = case["mesh"]
    counts = np.array([mesh[k] for k in ("nx", "ny", "nz")])
    if tuple(counts) != (20, 2, 4):
        raise ValueError("this reference is bounded to the 20x2x4 bridge case")
    lengths = np.array([mesh[k] for k in ("width", "height", "depth")])
    spacing = lengths / counts
    roles = np.asarray(mesh["roles"])
    cells = np.array([(x, y, z) for z in range(counts[2])
                      for y in range(counts[1]) for x in range(counts[0])])
    active = roles == 0
    if len(design) != active.sum() or refinement not in (1, 2):
        raise ValueError("invalid design or refinement")
    centers = (cells[active] + .5) * spacing
    radius = case["optimization"]["filter_radius"]
    distances = cKDTree(centers).sparse_distance_matrix(
        cKDTree(centers), radius, output_type="coo_matrix")
    weights = coo_matrix((radius-distances.data, (distances.row, distances.col)),
                         shape=distances.shape).tocsr()
    rho = np.where(roles == 1, 1., 0.)
    rho[active] = (weights @ design) / np.asarray(weights.sum(axis=1)).ravel()
    fine_counts = counts * refinement
    fine_cells = np.array([(x, y, z) for z in range(fine_counts[2])
                           for y in range(fine_counts[1]) for x in range(fine_counts[0])])
    parent = fine_cells // refinement
    parent_index = (parent[:, 2]*counts[1]+parent[:, 1])*counts[0]+parent[:, 0]
    fine_rho = rho[parent_index]
    spacing = lengths / fine_counts
    nodes = fine_cells[:, None, :] + _CORNERS[None, :, :]
    ids = (nodes[:, :, 2]*(fine_counts[1]+1)+nodes[:, :, 1])*(fine_counts[0]+1)+nodes[:, :, 0]
    dofs = (3*ids[:, :, None]+np.arange(3)).reshape(-1, 24)
    size = 3*int(np.prod(fine_counts+1))
    ke = _element_stiffness(*spacing, case["material"]["poisson_ratio"])
    young = (case["material"]["void_modulus"] +
             (case["material"]["young_modulus"]-case["material"]["void_modulus"])*fine_rho**3)
    rows, cols = np.repeat(dofs, 24, axis=1).ravel(), np.tile(dofs, (1, 24)).ravel()
    matrix = coo_matrix(((young[:, None, None]*ke).ravel(), (rows, cols)),
                        shape=(size, size)).tocsc()
    xyz = np.array([(x, y, z) for z in range(fine_counts[2]+1)
                    for y in range(fine_counts[1]+1) for x in range(fine_counts[0]+1)]) * spacing
    support = ((xyz[:, 2] == 0) & ((xyz[:, 0] <= .05*lengths[0]+1e-12) |
                                 (xyz[:, 0] >= .95*lengths[0]-1e-12)))
    fixed = (3*np.flatnonzero(support)[:, None]+np.arange(3)).ravel()
    free = np.setdiff1d(np.arange(size), fixed)
    top = fine_cells[:, 2] == fine_counts[2]-1
    top_ids = ids[top][:, _CORNERS[:, 2] == 1]
    force = np.zeros(size)
    traction = case["load"]["vertical_traction"]
    np.add.at(force, (3*top_ids+2).ravel(), traction*np.prod(spacing[:2])/4)
    u = np.zeros(size)
    u[free] = splu(matrix[free][:, free]).solve(force[free])
    residual = matrix @ u-force
    reaction = np.zeros(size)
    reaction[fixed] = residual[fixed]
    balance = (reaction+force).reshape(-1, 3)
    applied_moment = np.cross(xyz, force.reshape(-1, 3)).sum(axis=0)
    metrics = dict(compliance=float(force @ u), applied_force=float(force.sum()),
                   applied_moment=applied_moment.tolist(),
                   loaded_area=float(lengths[0]*lengths[1]),
                   free_residual=float(np.linalg.norm(residual[free])/np.linalg.norm(force)),
                   force_imbalance=float(np.linalg.norm(balance.sum(axis=0))),
                   moment_imbalance=float(np.linalg.norm(np.cross(xyz, balance).sum(axis=0))),
                   design_volume=float(rho[active].mean()), cells=len(fine_cells))
    if max(metrics[k] for k in ("free_residual", "force_imbalance", "moment_imbalance")) > 1e-8:
        raise ValueError(f"equilibrium failed: {metrics}")
    expected_moment = np.cross(lengths/2, [0., 0., traction*lengths[0]*lengths[1]])
    if not np.allclose(applied_moment, expected_moment, atol=1e-12, rtol=1e-12):
        raise ValueError("applied load moment mismatch")
    return metrics, rho


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--case", type=Path, required=True)
    p.add_argument("--design", type=Path, required=True)
    p.add_argument("--executable", required=True)
    args = p.parse_args()
    case = json.loads(args.case.read_text())
    if case["benchmark"] != "local_elasticity_transfer_3d" or case["load"]["clamp"] != "bottom_ends":
        p.error("requires a 3D bridge case")
    with args.design.open(newline="") as stream:
        design = [float(row["design_value"]) for row in csv.DictReader(stream)]
    result = []
    for refinement, policy in ((1, "coarse"), (2, "uniform")):
        request = dict(case["mesh"], **case["material"], bridge_support=True,
                       vertical_traction=case["load"]["vertical_traction"],
                       filter_radius=case["optimization"]["filter_radius"],
                       design=design, policy=policy)
        with tempfile.NamedTemporaryFile(mode="w", suffix=".json") as stream:
            json.dump(request, stream)
            stream.flush()
            native = json.loads(subprocess.check_output([
                args.executable, "--local-elasticity-transfer-3d", stream.name], text=True))
        ref, density = reference(case, np.asarray(design), refinement)
        ref["relative_native_gap"] = abs(ref["compliance"]-native["compliance"])/ref["compliance"]
        ref["native_density_gap"] = float(np.max(abs(density-native["physical_density"])))
        ref["native_free_residual"] = native["free_residual"]
        if (ref["relative_native_gap"] > 1e-8 or ref["native_density_gap"] > 1e-10 or
                native["free_residual"] > 1e-8):
            raise ValueError(f"native comparison failed: {ref}")
        result.append(ref)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

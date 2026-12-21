#!/usr/bin/env python3
"""Threshold and independently reanalyze the bridge adaptations."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.ndimage import label
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

from elasticity_3d_q1_reference import _CORNERS, _element_stiffness
from displacement_constraint_reference import _unit_element_stiffness
from l_bracket_stress_reference import element_operators, von_mises

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "realization"))
from density_grid_3d import DensityGrid3D  # noqa: E402
from voxel_surface import extract_voxel_surface  # noqa: E402
from extrude import validate_closed_surface  # noqa: E402
from planar_profile import trace_boundary_loops  # noqa: E402


def stress_diagnostics(u, dofs, spacing, poisson):
    """Equal-volume Gauss-point norms for full-material Q1 cells."""
    _, _, b, d, _ = element_operators(spacing, poisson)
    if len(spacing) == 2:
        # The planar assembler uses perimeter ordering, while b uses binary ordering.
        dofs = dofs.reshape(-1, 4, 2)[:, [0, 1, 3, 2], :].reshape(-1, 8)
        strain = np.einsum("qai,ci->cqa", b, u[dofs])
        lam = poisson / ((1+poisson)*(1-2*poisson))
        mu = 1 / (2*(1+poisson))
        xx, yy, gamma = np.moveaxis(strain, -1, 0)
        trace = lam*(xx+yy)
        stress = np.stack((trace+2*mu*xx, trace+2*mu*yy, trace,
                           mu*gamma, np.zeros_like(xx), np.zeros_like(xx)), axis=-1)
    else:
        strain = np.einsum("qai,ci->cqa", b, u[dofs])
        stress = np.einsum("ab,cqb->cqa", d, strain)
    vm, _ = von_mises(stress)
    peak = float(vm.max())
    return dict(maximum_sampled_von_mises=peak,
                volume_weighted_von_mises_rms=float(np.sqrt(np.mean(vm**2))),
                volume_weighted_von_mises_p4=float(np.mean(vm**4)**.25))


def solve(data, threshold):
    if data["dimension"] == 2:
        return solve_planar(data, threshold)
    if data["dimension"] != 3 or not 0 <= threshold <= 1:
        raise ValueError("requires a 3D bridge and threshold in [0, 1]")
    nx, ny, nz = data["counts"]
    lengths = np.array(data["lengths"])
    spacing = lengths / (nx, ny, nz)
    rho = np.asarray(data["density"]).reshape(nz, ny, nx)
    if not np.all(np.isfinite(rho)) or np.any((rho < 0) | (rho > 1)):
        raise ValueError("invalid density")
    if not np.isclose(data["support_width"]/spacing[0],
                      round(data["support_width"]/spacing[0])):
        raise ValueError("support width must align with the grid")
    strip = round(data["support_width"]/spacing[0])
    deck = round(data["deck_thickness"]/spacing[2])
    if not np.isclose(deck*spacing[2], data["deck_thickness"]):
        raise ValueError("deck must align with the grid")
    mask = rho >= threshold
    before = int(mask.sum())
    mask[-deck:] = True
    mask[0, :, :strip] = True
    mask[0, :, -strip:] = True
    labels, count = label(mask)
    anchors = np.concatenate((labels[-deck:].ravel(), labels[0, :, :strip].ravel(),
                              labels[0, :, -strip:].ravel()))
    if len(set(anchors)) != 1:
        return dict(threshold=threshold, status="rejected",
                    reason="deck and support strips are not face connected",
                    components=count)
    kept = mask & (labels == anchors[0])
    grid = DensityGrid3D(nx, ny, nz, (0., 0., 0.), tuple(spacing), tuple(lengths),
                         tuple(tuple(tuple(float(v) for v in row) for row in plane)
                               for plane in kept))
    try:
        validate_closed_surface(extract_voxel_surface(grid))
        surface_status = "valid"
    except ValueError as error:
        surface_status = str(error)
    cells = np.argwhere(kept)[:, ::-1]
    nodes = cells[:, None, :] + _CORNERS[None, :, :]
    ids = ((nodes[:, :, 2]*(ny+1)+nodes[:, :, 1])*(nx+1)+nodes[:, :, 0])
    dofs = (3*ids[:, :, None]+np.arange(3)).reshape(-1, 24)
    size = 3*(nx+1)*(ny+1)*(nz+1)
    ke = _element_stiffness(*spacing, data["poisson_ratio"])
    rows, cols = np.repeat(dofs, 24, axis=1).ravel(), np.tile(dofs, (1, 24)).ravel()
    matrix = coo_matrix((np.tile(ke.ravel(), len(cells)), (rows, cols)),
                        shape=(size, size)).tocsr()
    used = np.unique(dofs)
    xyz = np.array([(i*spacing[0], j*spacing[1], k*spacing[2])
                    for k in range(nz+1) for j in range(ny+1) for i in range(nx+1)])
    fixed_nodes = np.flatnonzero((xyz[:, 2] == 0) &
        ((xyz[:, 0] <= data["support_width"]+1e-12) |
         (xyz[:, 0] >= lengths[0]-data["support_width"]-1e-12)))
    fixed = (3*fixed_nodes[:, None]+np.arange(3)).ravel()
    free = np.setdiff1d(used, fixed)
    rhs = np.zeros(size)
    top = np.flatnonzero(cells[:, 2] == nz-1)
    top_nodes = ids[top][:, _CORNERS[:, 2] == 1]
    np.add.at(rhs, (3*top_nodes+2).ravel(), -1/(4*len(top)))
    u = np.zeros(size)
    u[free] = spsolve(matrix[free][:, free], rhs[free])
    residual = matrix @ u-rhs
    free_error = float(np.linalg.norm(residual[free])/np.linalg.norm(rhs[free]))
    reaction = np.zeros(size)
    reaction[fixed] = residual[fixed]
    force_error = float(np.linalg.norm((reaction+rhs).reshape(-1, 3).sum(axis=0)))
    moment_error = float(np.linalg.norm(np.cross(xyz, (reaction+rhs).reshape(-1, 3)).sum(axis=0)))
    if not np.all(np.isfinite(u)) or max(free_error, force_error, moment_error) > 1e-8:
        raise ArithmeticError("solid equilibrium gate failed")
    return dict(threshold=threshold, status="pass", surface_status=surface_status,
                components_before=count,
                threshold_cells=before, retained_cells=int(kept.sum()),
                volume_fraction=float(kept.mean()), compliance=float(rhs @ u),
                maximum_displacement=float(np.linalg.norm(u.reshape(-1, 3), axis=1).max()),
                applied_vertical_force=float(rhs.reshape(-1, 3)[:, 2].sum()),
                free_residual=free_error, force_imbalance=force_error,
                moment_imbalance=moment_error,
                **stress_diagnostics(u, dofs, spacing, data["poisson_ratio"]))


def solve_planar(data, threshold):
    if not 0 <= threshold <= 1:
        raise ValueError("threshold must be in [0, 1]")
    nx, ny = data["counts"]
    hx, hy = np.asarray(data["lengths"]) / (nx, ny)
    rho = np.asarray(data["density"]).reshape(ny, nx)
    if not np.all(np.isfinite(rho)) or np.any((rho < 0) | (rho > 1)):
        raise ValueError("invalid density")
    strip = round(data["support_width"] / hx)
    deck = round(data["deck_thickness"] / hy)
    if (strip < 1 or deck < 1 or not np.isclose(strip*hx, data["support_width"]) or
            not np.isclose(deck*hy, data["deck_thickness"])):
        raise ValueError("supports and deck must align with cells")
    mask = rho >= threshold
    before = int(mask.sum())
    mask[-deck:] = True
    mask[0, :strip] = mask[0, -strip:] = True
    labels, count = label(mask)
    anchors = np.concatenate((labels[-deck:].ravel(), labels[0, :strip], labels[0, -strip:]))
    if len(set(anchors)) != 1:
        return dict(threshold=threshold, status="rejected", components=count,
                    reason="deck and support strips are not face connected")
    kept = mask & (labels == anchors[0])
    try:
        trace_boundary_loops(kept.tolist())
        surface_status = "valid"
    except ValueError as error:
        surface_status = str(error)
    cells = np.argwhere(kept)[:, ::-1]
    corners = np.array([[0, 0], [1, 0], [1, 1], [0, 1]])
    nodes = cells[:, None, :] + corners
    ids = nodes[:, :, 1]*(nx+1)+nodes[:, :, 0]
    dofs = (2*ids[:, :, None]+np.arange(2)).reshape(-1, 8)
    size = 2*(nx+1)*(ny+1)
    ke = _unit_element_stiffness(hx, hy, data["poisson_ratio"])
    rows, cols = np.repeat(dofs, 8, axis=1).ravel(), np.tile(dofs, (1, 8)).ravel()
    matrix = coo_matrix((np.tile(ke.ravel(), len(cells)), (rows, cols)),
                        shape=(size, size)).tocsr()
    xy = np.array([(i*hx, j*hy) for j in range(ny+1) for i in range(nx+1)])
    fixed_nodes = np.flatnonzero((xy[:, 1] == 0) &
        ((xy[:, 0] <= data["support_width"]+1e-12) |
         (xy[:, 0] >= data["lengths"][0]-data["support_width"]-1e-12)))
    fixed = (2*fixed_nodes[:, None]+np.arange(2)).ravel()
    free = np.setdiff1d(np.unique(dofs), fixed)
    rhs = np.zeros(size)
    top = np.flatnonzero(cells[:, 1] == ny-1)
    np.add.at(rhs, (2*ids[top][:, corners[:, 1] == 1]+1).ravel(), -1/(2*len(top)))
    u = np.zeros(size)
    u[free] = spsolve(matrix[free][:, free], rhs[free])
    residual = matrix @ u-rhs
    free_error = float(np.linalg.norm(residual[free])/np.linalg.norm(rhs[free]))
    reaction = np.zeros(size)
    reaction[fixed] = residual[fixed]
    forces = (reaction+rhs).reshape(-1, 2)
    force_error = float(np.linalg.norm(forces.sum(axis=0)))
    moment_error = float(abs(np.sum(xy[:, 0]*forces[:, 1]-xy[:, 1]*forces[:, 0])))
    if not np.all(np.isfinite(u)) or max(free_error, force_error, moment_error) > 1e-8:
        raise ArithmeticError("solid equilibrium gate failed")
    return dict(threshold=threshold, status="pass", surface_status=surface_status,
                components_before=count, threshold_cells=before, retained_cells=int(kept.sum()),
                volume_fraction=float(kept.mean()), compliance=float(rhs @ u),
                maximum_displacement=float(np.linalg.norm(u.reshape(-1, 2), axis=1).max()),
                applied_vertical_force=float(rhs.reshape(-1, 2)[:, 1].sum()),
                free_residual=free_error, force_imbalance=force_error,
                moment_imbalance=moment_error,
                **stress_diagnostics(u, dofs, (hx, hy), data["poisson_ratio"]))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("field", type=Path)
    p.add_argument("--threshold", type=float, action="append", required=True)
    args = p.parse_args()
    data = json.loads(args.field.read_text())
    print(json.dumps([solve(data, t) for t in args.threshold], indent=2))


if __name__ == "__main__":
    main()

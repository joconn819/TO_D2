#!/usr/bin/env python3
"""Independent Q1 sharp-solid stress check for a thresholded 3D L-bracket."""

import argparse
import csv
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.ndimage import label, generate_binary_structure
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

from l_bracket_stress_reference import element_operators, principal_stresses, von_mises
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from compare_l_bracket_stress_3d import read_density


def evaluate(path, n, nz, threshold, refinement=1):
    if n not in (20, 40, 60) or not 1 <= nz <= 6 or n*n*nz > 21600:
        raise ValueError("grid exceeds the bounded pilot")
    if not 0 < threshold <= 1:
        raise ValueError("threshold must be in (0,1]")
    if (refinement not in (1, 2, 3) or n * refinement > 60 or
            nz * refinement > 6 or n*n*nz*refinement**3 > 21600):
        raise ValueError("refined grid exceeds the bounded pilot")
    density = read_density(path, n, nz)
    mask = np.zeros((n, n, nz), dtype=bool)
    for (i, j, k), value in density.items():
        mask[i, j, k] = value >= threshold
    # Preserve the entire physical support and traction faces.
    anchors = np.zeros_like(mask)
    anchors[:2*n//5, n-1, :] = True
    anchors[19*n//20:, 2*n//5-1, :] = True
    added = int(np.count_nonzero(anchors & ~mask))
    mask |= anchors
    components, count = label(mask, generate_binary_structure(3, 1))
    anchor_components = np.unique(components[anchors])
    if len(anchor_components) != 1:
        raise ValueError("support and load anchors are not face connected")
    keep = components == anchor_components[0]
    removed = int(np.count_nonzero(mask & ~keep))
    mask = keep
    source_shape = [n, n, nz]
    if refinement > 1:
        # Subdivide the accepted sharp mask without changing its geometry.
        for axis in range(3):
            mask = np.repeat(mask, refinement, axis=axis)
        n *= refinement
        nz *= refinement
    origins = np.argwhere(mask)
    spacing = np.array((1., 1., .2)) / (n, n, nz)
    corners, quadrature, b, d, ke = element_operators(spacing, .25)
    nodes = origins[:, None, :] + corners[None, :, :]
    strides = np.cumprod((1, n+1, n+1))
    ids = nodes @ strides
    used, inverse = np.unique(ids, return_inverse=True)
    dofs = (inverse.reshape(ids.shape)[..., None]*3 + np.arange(3)).reshape(len(ids), -1)
    size = len(used)*3
    rows = np.repeat(dofs, dofs.shape[1], axis=1).ravel()
    cols = np.tile(dofs, (1, dofs.shape[1])).ravel()
    values = np.broadcast_to(ke, (len(dofs), *ke.shape)).ravel()
    matrix = coo_matrix((values, (rows, cols)), shape=(size, size)).tocsc()
    coords = np.stack([(used//s) % m for s, m in
                       zip(strides, (n+1, n+1, nz+1))], axis=-1)
    fixed = (np.flatnonzero(coords[:, 1] == n)[:, None]*3 + np.arange(3)).ravel()
    free = np.setdiff1d(np.arange(size), fixed)
    force = np.zeros(size)
    loaded = ((origins[:, 0] >= 19*n//20) & (origins[:, 1] == 2*n//5-1))
    face = np.flatnonzero(corners[:, 1] == 1)
    load_dofs = dofs.reshape(len(dofs), -1, 3)[loaded][:, face, 1]
    if not load_dofs.size:
        raise ValueError("empty traction face")
    np.add.at(force, load_dofs.ravel(), -1./load_dofs.size)
    u = np.zeros(size)
    u[free] = splu(matrix[free][:, free]).solve(force[free])
    residual = matrix @ u - force
    relative = float(np.linalg.norm(residual[free])/np.linalg.norm(force[free]))
    balance = float(abs(residual[fixed[fixed % 3 == 1]].sum()+force.sum()))
    strain = np.einsum("qai,ci->cqa", b, u[dofs])
    stress = np.einsum("ab,cqb->cqa", d, strain)
    vm, _ = von_mises(stress)
    principal = principal_stresses(stress)
    sample_points = (origins[:, None, :] + quadrature[None, :, :]) * spacing
    peak_cell, peak_q = np.unravel_index(np.argmax(vm), vm.shape)
    x, y = sample_points[..., 0], sample_points[..., 1]
    response_region = ((y < .9) & (np.hypot(x-.4, y-.4) >= .1) &
                       (np.hypot(x-.975, y-.4) >= .1))
    if not np.any(response_region):
        raise ValueError("empty optimization stress sampling region")
    if not math.isfinite(relative) or relative > 1e-8 or balance > 1e-8:
        raise ValueError("solid equilibrium gate failed")
    return {"threshold": threshold, "box_shape": [n, n, nz],
            "source_box_shape": source_shape, "refinement": refinement,
            "active_cells": len(density), "solid_cells": len(origins),
            "initial_face_components": count, "removed_unanchored_cells": removed,
            "added_anchor_cells": added, "dofs": size, "sample_count": int(vm.size),
            "maximum_sampled_von_mises_stress": float(vm.max()),
            "peak_sample_xyz": sample_points[peak_cell, peak_q].tolist(),
            "optimization_region_sampled_maximum": float(vm[response_region].max()),
            "region_quadrature_volume": float(response_region.sum() * np.prod(spacing) / len(quadrature)),
            "region_mean_von_mises": float(vm[response_region].mean()),
            "region_rms_von_mises": float(np.sqrt(np.mean(vm[response_region]**2))),
            "region_maximum_principal_stress": float(principal[..., 2][response_region].max()),
            "region_minimum_principal_stress": float(principal[..., 0][response_region].min()),
            "maximum_principal_stress": float(principal[..., 2].max()),
            "minimum_principal_stress": float(principal[..., 0].min()),
            "compliance": float(force @ u), "relative_free_residual": relative,
            "vertical_force_imbalance": balance,
            "solid_volume": float(len(origins)*np.prod(spacing)),
            "stress_sampling": "all solid cells, eight Q1 Gauss points per cell",
            "continuous_peak_bound": False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--density", required=True, type=Path)
    parser.add_argument("--n", required=True, type=int)
    parser.add_argument("--nz", required=True, type=int)
    parser.add_argument("--threshold", required=True, type=float, action="append",
                        help="repeat to evaluate a threshold sweep")
    parser.add_argument("--refinement", type=int, choices=(1, 2, 3), default=1,
                        help="subdivide each accepted solid voxel on all axes")
    args = parser.parse_args()
    results = []
    for threshold in args.threshold:
        try:
            results.append(evaluate(args.density, args.n, args.nz, threshold,
                                    args.refinement))
        except ValueError as error:
            results.append({"threshold": threshold, "error": str(error)})
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()

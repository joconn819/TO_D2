#!/usr/bin/env python3
"""Independent Q1 sharp-solid stress check for a thresholded 3D L-bracket."""

import argparse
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


def retained_mask(path, n, nz, threshold, refinement=1):
    """Threshold active cells and retain the face-connected clamp and load."""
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
    return keep, {"active_cells": len(density), "initial_face_components": count,
                  "removed_unanchored_cells": removed, "added_anchor_cells": added,
                  "attachment_cells_xyz": {
                      "clamp_y_1": np.argwhere(anchors & (np.arange(n)[None, :, None] == n-1)).tolist(),
                      "traction_y_0.4": np.argwhere(anchors & (np.arange(n)[None, :, None] == 2*n//5-1)).tolist(),
                  }}


def solid_response(vm, principal, specification):
    """Evaluate the requested signed KS on retained regional samples."""
    kind = specification["type"]
    samples = {"ks_maximum_von_mises_stress": vm,
               "ks_maximum_principal_stress": principal[..., 2],
               "ks_minimum_principal_stress": principal[..., 0]}[kind]
    sign = -1 if kind == "ks_minimum_principal_stress" else 1
    beta = specification["ks_parameter"]
    aggregation = specification.get("aggregation", "conservative_maximum")
    extreme = float(np.max(sign * samples))
    total = float(np.exp(beta * (sign * samples - extreme)).sum())
    if aggregation == "volume_normalized_log_mean_exp":
        total /= samples.size
    response = sign * (extreme + math.log(total) / beta)
    result = dict(type=kind, aggregation=aggregation, ks_parameter=beta,
                  value=response, sampled_extreme=sign * extreme, sample_count=int(samples.size))
    key = "lower_bound" if sign < 0 else "upper_bound"
    if key in specification:
        bound = specification[key]
        residual = sign * (response - bound) / specification["scale"]
        result.update({key: bound}, normalized_residual=residual,
                      ks_feasible=residual <= 1e-6,
                      sampled_extreme_feasible=extreme <= sign * bound)
    return result


def evaluate(path, n, nz, threshold, refinement=1, *, output_prefix=None,
             stress_specification=None):
    mask, metadata = retained_mask(path, n, nz, threshold, refinement)
    return evaluate_mask(mask, metadata, threshold, refinement, output_prefix=output_prefix,
                         stress_specification=stress_specification)


def evaluate_mask(mask, metadata, threshold, refinement=1, *, output_prefix=None,
                  stress_specification=None, return_work=False):
    """Solve an anchored bracket mask, optionally retaining element work for ranking."""
    n, ny, nz = mask.shape
    if (mask.dtype != bool or n != ny or n not in (20, 40, 60) or nz < 1 or
            refinement not in (1, 2, 3) or n*refinement > 60 or nz*refinement > 6):
        raise ValueError("invalid or oversized bracket mask")
    if (mask[2*n//5:, 2*n//5:].any() or not mask[:2*n//5, -1].all() or
            not mask[19*n//20:, 2*n//5-1].all() or label(mask)[1] != 1):
        raise ValueError("invalid notch, attachment or disconnected mask")
    source_mask = mask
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
    reactions = np.zeros_like(force)
    reactions[fixed] = residual[fixed]
    external = (force + reactions).reshape(-1, 3)
    force_error = float(np.linalg.norm(external.sum(axis=0)))
    moment_error = float(np.linalg.norm(np.cross(coords * spacing, external).sum(axis=0)))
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
    if not all(math.isfinite(v) and v <= 1e-8
               for v in (relative, force_error, moment_error)):
        raise ValueError("solid equilibrium gate failed")
    result = {"threshold": threshold, "box_shape": [n, n, nz],
            "source_box_shape": source_shape, "refinement": refinement,
            **metadata, "solid_cells": len(origins),
            "force_imbalance": force_error, "moment_imbalance": moment_error,
            "dofs": size, "sample_count": int(vm.size),
            "maximum_sampled_von_mises_stress": float(vm.max()),
            "volume_weighted_von_mises_rms": float(np.sqrt(np.mean(vm**2))),
            "volume_weighted_von_mises_p4": float(np.mean(vm**4)**.25),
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
    if stress_specification is not None:
        result["solid_region_response"] = solid_response(
            vm[response_region], principal[response_region], stress_specification)
    if output_prefix is not None:
        # The voxel exporter receives the final binary mask. The physical load
        # is on the notch, so a bounding-box face attachment would be incorrect.
        sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "realization"))
        from density_grid_3d import DensityGrid3D
        from voxel_realization import realize_vtu_to_voxel_solid
        nx, ny, depth = source_shape
        grid = DensityGrid3D(nx, ny, depth, (0., 0., 0.),
                             (1./nx, 1./ny, .2/depth), (1., 1., .2),
                             source_mask.transpose(2, 1, 0).astype(float).tolist())
        prefix = str(output_prefix)
        exported = realize_vtu_to_voxel_solid(
            grid, stl_path=prefix+".stl", record_path=prefix+".realization.json",
            mask_path=prefix+".mask.bin", source_run_id=Path(prefix).name,
            units="m", threshold=threshold)
        volume = exported.record["geometry"]["enclosed_volume"]
        if not math.isclose(volume, result["solid_volume"], rel_tol=1e-10):
            raise ValueError("STL and solid analysis volumes disagree")
        result.update(stl=exported.stl_path.name, mask=exported.mask_path.name,
                      realization_record=exported.record_path.name,
                      geometry_input="anchored and cleaned binary mask")
    if return_work:
        work = np.zeros_like(mask, dtype=float)
        work[tuple(origins.T)] = np.einsum("ci,ij,cj->c", u[dofs], ke, u[dofs])
        if not math.isclose(float(work.sum()), result["compliance"], rel_tol=1e-8):
            raise ValueError("element work does not sum to compliance")
        return result, work
    return result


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

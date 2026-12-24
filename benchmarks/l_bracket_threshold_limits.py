#!/usr/bin/env python3
"""Find the largest valid solid within budget by uniform bracket thresholding."""
import argparse
import json
import subprocess
import math
from pathlib import Path
import sys

import numpy as np
from scipy.ndimage import label
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

from l_bracket_stress_reference import LBracket, von_mises, principal_stresses
from l_bracket_realized_3d import solid_response

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "realization")]
from compare_l_bracket_stress_2d import read_field
from compare_l_bracket_stress_3d import read_density
from density_grid_3d import DensityGrid3D
from planar_profile import trace_boundary_loops
from voxel_surface import extract_voxel_surface


def connected_mask(values, anchors, threshold):
    """The component touching every anchor, or None if they are separated."""
    components, _ = label((values >= threshold) | anchors)
    ids = np.unique(components[anchors])
    return components == ids[0] if len(ids) == 1 else None


def check_geometry(raw, retained):
    if raw.ndim == 2:
        # The imported runner checks both the initial and attached profiles.
        trace_boundary_loops(raw.T.tolist(), require_single_component=False)
        trace_boundary_loops(retained.T.tolist())
    else:
        nx, ny, nz = raw.shape
        grid = DensityGrid3D(nx, ny, nz, (0., 0., 0.), (1/nx, 1/ny, .2/nz),
                             (1., 1., .2), retained.T.astype(float).tolist())
        extract_voxel_surface(grid)


def search(values, anchors, fraction):
    """Use the nesting of superlevel sets to bound the exact search interval."""
    active = np.isfinite(values)
    if (values.shape != anchors.shape or not anchors.any() or
            np.any(anchors & ~active) or not 0 < fraction <= 1 or
            np.any(values[active] <= 0) or np.any(values[active] > 1)):
        raise ValueError("invalid bracket field, attachments or budget")
    count = int(active.sum())
    limit = math.floor(count * fraction)
    # Inclusive thresholds at distinct positive densities cover every nonempty
    # superlevel set. Ties enter together. Above the maximum only anchors remain.
    levels = np.unique(np.append(values[active], 1.))
    lo, hi = 0, len(levels)
    if connected_mask(values, anchors, levels[lo]) is None:
        raise ValueError("attachments are disconnected on the full domain")
    while hi - lo > 1:
        middle = (lo + hi) // 2
        if connected_mask(values, anchors, levels[middle]) is None:
            hi = middle
        else:
            lo = middle
    last = lo
    minimum = int(connected_mask(values, anchors, levels[last]).sum())
    result = dict(shape=list(values.shape), active_cells=count, budget_cells=limit,
                  target_fraction=fraction, distinct_thresholds=len(levels),
                  maximum_connected_threshold=float(levels[last]),
                  minimum_anchored_cells=minimum, minimum_anchored_fraction=minimum/count,
                  next_disconnected_threshold=float(levels[hi]) if hi < len(levels) else None,
                  candidates_checked=0)
    if minimum > limit:
        return dict(result, status="connected_component_exceeds_budget")

    # Only the 3D runner removes islands. Include them in the 2D volume.
    def mask(index):
        raw = values >= levels[index]
        if values.ndim == 2:
            return raw | anchors
        return connected_mask(values, anchors, levels[index])

    lo, hi = -1, last + 1
    while hi - lo > 1:
        middle = (lo + hi) // 2
        if mask(middle).sum() > limit:
            lo = middle
        else:
            hi = middle
    for i in range(hi, last + 1):
        result["candidates_checked"] += 1
        retained = mask(i)
        try:
            check_geometry(values >= levels[i], retained)
        except ValueError:
            continue
        return dict(result, status="geometry_feasible", threshold=float(levels[i]),
                    threshold_lower_exclusive=float(levels[i-1]) if i else 0.,
                    retained_cells=int(retained.sum()), fraction=float(retained.sum()/count))
    return dict(result, status="no_valid_geometry_within_budget")


def field_and_anchors(path, n, nz):
    field = read_density(path, n, nz) if nz else read_field(path.parent, n)
    values = np.full((n, n, nz) if nz else (n, n), np.nan)
    for index, value in field.items():
        values[index] = value
    anchors = np.zeros_like(values, dtype=bool)
    anchors[:2*n//5, n-1] = True
    anchors[19*n//20:, 2*n//5-1] = True
    return values, anchors


def audit(path, n, nz=0):
    values, anchors = field_and_anchors(path, n, nz)
    return dict(field=str(path.relative_to(ROOT)), **search(values, anchors, .4))


def plane_stress(n, mask, specification, model=None):
    """Independent full-modulus Q1 solve on retained plane-stress cells."""
    model = LBracket(n) if model is None else model
    retained = mask[tuple(model.origins.T)]
    dofs = model.dofs[retained]
    values = np.broadcast_to(model.ke, (len(dofs), 8, 8))
    rows = model.rows.reshape(-1, 64)[retained].ravel()
    cols = model.cols.reshape(-1, 64)[retained].ravel()
    matrix = coo_matrix((values.ravel(), (rows, cols)), shape=(model.size,)*2).tocsc()
    used = np.unique(dofs)
    if np.any(model.force[np.setdiff1d(np.arange(model.size), used)]):
        raise ValueError("missing traction nodes")
    free = np.setdiff1d(used, model.fixed)
    u = np.zeros(model.size)
    u[free] = splu(matrix[free][:, free]).solve(model.force[free])
    reactions = matrix @ u - model.force
    residual = float(np.linalg.norm(reactions[free]) /
                     np.linalg.norm(model.force[free]))
    if not math.isfinite(residual) or residual > 1e-8:
        raise ValueError("independent equilibrium gate failed")
    support = reactions[model.fixed].reshape(-1, 2)
    imbalance = float(np.linalg.norm(support.sum(axis=0)+model.force.reshape(-1, 2).sum(axis=0)))
    if not imbalance <= 1e-8:
        raise ValueError("independent force balance gate failed")
    strain = np.einsum("qai,ci->cqa", model.b, u[dofs])
    stress = np.einsum("ab,cqb->cqa", model.d, strain)
    vm, _ = von_mises(stress)
    region = model.sample[retained]
    return dict(compliance=float(model.force @ u), free_residual=residual,
                force_imbalance=imbalance, sampled_area=float(region.sum()/(4*n*n)),
                sampled_peak=float(vm.max()), regional_response=solid_response(
                    vm[region], principal_stresses(stress[region]), specification))


def verify_planar(key, result, executable):
    n = result["shape"][0]
    kind = "ks-stress-feasible" if key.startswith("normalized") else "conservative-stress"
    case = ROOT / f"cases/l-bracket-{n}x{n}-{kind}.json"
    path = ROOT / result["field"]
    threshold = result["threshold"]
    command = [sys.executable, str(ROOT / "benchmarks/l_bracket_realized_sweep_2d.py"),
               "--case", str(case), "--field", str(path.parent), "--executable",
               str(executable), "--threshold", str(threshold)]
    native = json.loads(subprocess.check_output(command, timeout=90))[0]
    if native["status"] != "realized" or native["solid"]["retained_cells"] != result["retained_cells"]:
        raise ValueError(f"native realization mismatch for {key}: {native}")
    values, anchors = field_and_anchors(path, n, 0)
    reference = plane_stress(n, (values >= threshold) | anchors,
                             json.loads(case.read_text())["constraints"][0])
    errors = {name: abs(reference[name] / native["solid"][metric] - 1)
              for name, metric in (("compliance", "compliance"),
                                   ("sampled_peak", "maximum_sampled_von_mises_stress"))}
    if not all(error <= 1e-7 for error in errors.values()):
        raise ValueError(f"native and independent results differ for {key}: {errors}")
    result.update(native=native, independent=reference, relative_errors=errors)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, help="run native and independent planar checks")
    args = parser.parse_args()
    base = ROOT / "docs/assets/data"
    conservative = base / "l-bracket-conservative-refinement-20261216"
    peaks = base / "l-bracket-optimized-peaks-20261216"
    results = {}
    for n in (20, 40, 80, 160):
        group = "native-stress-normalized" if n <= 40 else "optimized-refinement"
        directory = base / f"l-bracket-{group}-20261216" / f"{n}x{n}"
        results[f"normalized-2d-{n}"] = audit(directory / "density.csv", n)
        directory = peaks / "conservative-2d" if n == 20 else conservative / f"2d-{n}"
        results[f"conservative-2d-{n}"] = audit(directory / "density.csv", n)
    for n in (20, 40):
        directory = base / "l-bracket-native-stress-3d-normalized-20261216" / f"{n}x{n}x{n//10}"
        results[f"normalized-3d-{n}"] = audit(directory / "density.csv", n, n//10)
        directory = conservative / ("3d-20-equal40" if n == 20 else "3d-40")
        results[f"conservative-3d-{n}"] = audit(directory / "density.csv", n, n//10)
    for backend in ("serial", "cuda"):
        directory = base / "bracket-realization-3d-20261221" / backend
        results[f"portable-3d-{backend}"] = audit(
            directory / "l-bracket-3d-realized-stress.density.csv", 20, 2)
    if args.executable:
        for key, result in results.items():
            if result["status"] == "geometry_feasible" and len(result["shape"]) == 2:
                verify_planar(key, result, args.executable)
    print(json.dumps(results, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()

"""Independent SIMP/OC optimizer for the frozen half-MBB Q2 case.

This implementation uses NumPy/SciPy only. It shares neither deal.II nor
TO_D2 model/optimizer code. The FE convention follows the independent Q2
fixed-field evaluator in :mod:`mbb_q2_reference`; the cell filter and OC
update are independently implemented from the archived case settings.

The design variable is a 60-by-20 cellwise field. The physical density is the
normalized cone-filter average ``rho = W x`` (the density-filter, Top88
``ft=2`` convention). Compliance sensitivities are differentiated with
respect to physical density and mapped back with ``W.T``. OC uses SIMP p=3,
move 0.2, bounds [0,1], and a bisection volume multiplier.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

try:
    from mbb_q2_reference import _element_stiffness
except ImportError:
    from benchmarks.mbb_q2_reference import _element_stiffness


def cone_filter(nx: int, ny: int, dx: float, dy: float, radius: float):
    """Return dense small-grid W with the repository's row-normalized cone."""
    if nx < 1 or ny < 1 or min(dx, dy, radius) <= 0:
        raise ValueError("invalid filter grid or radius")
    n = nx * ny
    w = np.zeros((n, n), dtype=np.float64)
    reach_x = min(nx - 1, math.ceil(radius / dx))
    reach_y = min(ny - 1, math.ceil(radius / dy))
    for row in range(n):
        x, y = row % nx, row // nx
        for yy in range(max(0, y - reach_y), min(ny, y + reach_y + 1)):
            for xx in range(max(0, x - reach_x), min(nx, x + reach_x + 1)):
                distance = math.hypot((xx - x) * dx, (yy - y) * dy)
                weight = radius - distance
                if weight > 0.0:
                    w[row, yy * nx + xx] = weight
        total = w[row].sum()
        if total <= 0:
            raise ValueError("empty density-filter neighborhood")
        w[row] /= total
    return w


def make_mesh(nx: int, ny: int, width: float, height: float):
    """Precompute Q2 element DOFs and unit-modulus local stiffness."""
    nodes_y = 2 * ny + 1
    ndofs = 2 * (2 * nx + 1) * nodes_y
    edofs = np.empty((nx * ny, 18), dtype=np.int64)
    k = 0
    for iy in range(ny):
        for ix in range(nx):
            nodes = [(2 * ix + sx) * nodes_y + (2 * iy + sy)
                     for sx in range(3) for sy in range(3)]
            edofs[k] = [2 * node + c for node in nodes for c in range(2)]
            k += 1
    ke = _element_stiffness(width / nx, height / ny, 1.0, 0.3, 1.0)
    rows = np.repeat(edofs, 18, axis=1).ravel()
    cols = np.tile(edofs, (1, 18)).ravel()
    load = np.zeros(ndofs)
    load[1] = -1.0
    fixed = [2 * iy for iy in range(nodes_y)]
    fixed.append(2 * ((2 * nx) * nodes_y + 2 * ny) + 1)
    fixed = np.unique(np.asarray(fixed, dtype=np.int64))
    free = np.setdiff1d(np.arange(ndofs, dtype=np.int64), fixed,
                        assume_unique=True)
    return edofs, ke, rows, cols, load, fixed, free, ndofs


def solve_design(physical_density: np.ndarray, mesh, penalty: float = 3.0,
                 stiffness_floor: float = 1.0e-9):
    """Assemble and solve; return compliance, element energies and residual."""
    edofs, ke, rows, cols, load, fixed, free, ndofs = mesh
    rho = np.asarray(physical_density, dtype=np.float64).ravel()
    scale = stiffness_floor + (1.0 - stiffness_floor) * rho ** penalty
    values = (scale[:, None, None] * ke[None, :, :]).ravel()
    matrix = coo_matrix((values, (rows, cols)), shape=(ndofs, ndofs)).tocsc()
    matrix.sum_duplicates()
    displacement = np.zeros(ndofs)
    displacement[free] = splu(matrix[free, :][:, free]).solve(load[free])
    ue = displacement[edofs]
    energy = np.einsum("ei,ij,ej->e", ue, ke, ue, optimize=True)
    residual = matrix @ displacement - load
    compliance = float(load @ displacement)
    relative_residual = float(np.linalg.norm(residual[free]) /
                              max(1.0, np.linalg.norm(load[free])))
    return compliance, energy, relative_residual


def physical_compliance_gradient(physical_density: np.ndarray,
                                 element_energy: np.ndarray,
                                 penalty: float = 3.0,
                                 stiffness_floor: float = 1e-9):
    """Derivative of compliance with respect to each cell's physical rho."""
    rho = np.asarray(physical_density, dtype=np.float64).ravel()
    energy = np.asarray(element_energy, dtype=np.float64).ravel()
    if rho.shape != energy.shape:
        raise ValueError("density and element-energy arrays must have equal size")
    return (-penalty * (1.0 - stiffness_floor) *
            np.maximum(rho, 0.0) ** (penalty - 1.0) * energy)


def oc_update(x: np.ndarray, sensitivity: np.ndarray, target_fraction: float,
              move: float = 0.2, lower: float = 0.0, upper: float = 1.0,
              volume_weights: np.ndarray | None = None,
              cell_volume: float = 1.0):
    """Repository-matched OC update with a scalar volume bisection."""
    lo_x = np.maximum(lower, x - move)
    hi_x = np.minimum(upper, x + move)
    dv = (np.full_like(x, cell_volume) if volume_weights is None else
          np.asarray(volume_weights, dtype=np.float64).ravel())
    if dv.shape != x.shape or np.any(~np.isfinite(dv)) or np.any(dv <= 0):
        raise ValueError("volume weights must be positive and match the design")
    target = target_fraction * x.size * cell_volume

    def trial(multiplier):
        ratio = np.sqrt(np.maximum(-sensitivity, 1e-30) /
                        (multiplier * cell_volume))
        return np.clip(x * ratio, lo_x, hi_x)

    lam_lo, lam_hi = 0.0, 1.0
    while float(np.dot(trial(lam_hi), dv)) > target and lam_hi < 1e30:
        lam_hi *= 2.0
    for _ in range(80):
        lam = 0.5 * (lam_lo + lam_hi)
        if float(np.dot(trial(lam), dv)) > target:
            lam_lo = lam
        else:
            lam_hi = lam
    return trial(0.5 * (lam_lo + lam_hi))


def optimize(nx: int = 60, ny: int = 20, width: float = 3.0,
             height: float = 1.0, target_volume: float = 0.5,
             filter_radius: float = 0.075, penalty: float = 3.0,
             stiffness_floor: float = 1e-9, move_limit: float = 0.2,
             change_tolerance: float = 0.01, max_iterations: int = 500,
             progress=None):
    """Run the independent Q2 SIMP/OC trajectory."""
    mesh = make_mesh(nx, ny, width, height)
    w = cone_filter(nx, ny, width / nx, height / ny, filter_radius)
    design_volume_gradient = w.T @ np.full(nx * ny, width * height / (nx * ny))
    x = np.full(nx * ny, target_volume, dtype=np.float64)
    history = []
    start = time.perf_counter()
    stop_reason = "iteration_limit"
    max_residual = 0.0
    for it in range(1, max_iterations + 1):
        physical = np.clip(w @ x, 0.0, 1.0)
        compliance, energy, residual = solve_design(
            physical.reshape(ny, nx), mesh, penalty, stiffness_floor)
        max_residual = max(max_residual, residual)
        dphys = physical_compliance_gradient(
            physical, energy, penalty, stiffness_floor)
        # Chain rule for rho = W x; no sensitivity-filter heuristic.
        dx = w.T @ dphys
        x_new = oc_update(x, dx, target_volume, move_limit, 0.0, 1.0,
                          design_volume_gradient,
                          width * height / (nx * ny))
        change = float(np.max(np.abs(x_new - x)))
        row = {"iteration": it, "compliance": compliance,
               "volume_fraction": float(physical.mean()),
               "design_volume_fraction": float(x.mean()),
               "maximum_change": change,
               "relative_free_residual": residual}
        history.append(row)
        if progress is not None:
            progress(row)
        x = x_new
        if change < change_tolerance:
            stop_reason = "change_tolerance"
            break

    # Evaluate the returned design, not the preceding update's state.
    final_physical = np.clip(w @ x, 0.0, 1.0)
    final_compliance, _, final_residual = solve_design(
        final_physical.reshape(ny, nx), mesh, penalty, stiffness_floor)
    max_residual = max(max_residual, final_residual)
    return {
        "design_density": x.reshape(ny, nx),
        "physical_density": final_physical.reshape(ny, nx),
        "history": history,
        "summary": {
            "classification": "independent numerical Q2 SIMP/OC half-MBB optimizer check",
            "independent_of": ["deal.II", "TO_D2 model assembly", "TO_D2 optimizer"],
            "nx": nx, "ny": ny, "width": width, "height": height,
            "polynomial_degree": 2, "physics": "plane-stress elasticity",
            "optimizer": "optimality criteria", "material_interpolation": "SIMP",
            "penalty": penalty, "filter": "normalized cone density filter (Top88 ft=2)",
            "filter_radius": filter_radius, "volume_fraction_target": target_volume,
            "move_limit": move_limit, "minimum_density": 0.0,
            "minimum_stiffness_ratio": stiffness_floor,
            "iterations": len(history), "stop_reason": stop_reason,
            "maximum_change": history[-1]["maximum_change"] if history else 0.0,
            "design_volume_fraction": float(x.mean()),
            "physical_volume_fraction": float(final_physical.mean()),
            "final_compliance": final_compliance,
            "relative_free_residual_max": max_residual,
            "wall_seconds": time.perf_counter() - start,
        },
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--nx", type=int, default=60)
    ap.add_argument("--ny", type=int, default=20)
    ap.add_argument("--width", type=float, default=3.0)
    ap.add_argument("--height", type=float, default=1.0)
    ap.add_argument("--volume", type=float, default=0.5)
    ap.add_argument("--filter-radius", type=float, default=0.075)
    ap.add_argument("--penalty", type=float, default=3.0)
    ap.add_argument("--stiffness-floor", type=float, default=1e-9)
    ap.add_argument("--move-limit", type=float, default=0.2)
    ap.add_argument("--change-tolerance", type=float, default=0.01)
    ap.add_argument("--max-iterations", type=int, default=500)
    ap.add_argument("--output-dir", type=Path, required=True)
    args = ap.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    def progress(row):
        if row["iteration"] == 1 or row["iteration"] % 10 == 0:
            print(f"{row['iteration']:4d} C={row['compliance']:.10f} "
                  f"V={row['physical_volume_fraction'] if 'physical_volume_fraction' in row else row['volume_fraction']:.8f} "
                  f"change={row['maximum_change']:.6g}", flush=True)
    result = optimize(args.nx, args.ny, args.width, args.height, args.volume,
                      args.filter_radius, args.penalty, args.stiffness_floor,
                      args.move_limit, args.change_tolerance,
                      args.max_iterations, progress)
    out = args.output_dir
    np.save(out / "design-density.npy", result["design_density"])
    np.save(out / "physical-density.npy", result["physical_density"])
    with (out / "history.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(result["history"][0]),
                                lineterminator="\n")
        writer.writeheader(); writer.writerows(result["history"])
    result["summary"]["design_density_sha256"] = hashlib.sha256(
        result["design_density"].astype("<f8").tobytes()).hexdigest()
    result["summary"]["physical_density_sha256"] = hashlib.sha256(
        result["physical_density"].astype("<f8").tobytes()).hexdigest()
    (out / "summary.json").write_text(json.dumps(result["summary"], indent=2) + "\n")
    print(json.dumps(result["summary"], indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

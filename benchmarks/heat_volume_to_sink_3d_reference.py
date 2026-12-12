#!/usr/bin/env python3
"""Independent sparse Q1 reference for a 3D heat volume-to-sink case.

The scalar hexahedral assembly and solve are independent of TO_D2. The shared
VTU reader is used only to decode and validate its structured cell-density
field. Dependencies: NumPy and SciPy (benchmarks/reference-requirements.txt).
"""

import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from density_grid_3d import read_vtu_density_3d  # noqa: E402

_CORNERS = np.asarray([
    [0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0],
    [0, 0, 1], [1, 0, 1], [0, 1, 1], [1, 1, 1],
], dtype=np.int64)
_GAUSS = 0.5 * (1.0 + np.asarray([-1.0, 1.0]) / math.sqrt(3.0))


def _mesh(case: dict) -> tuple[tuple[int, int, int], tuple[float, float, float],
                                tuple[float, float, float]]:
    mesh = case["mesh"]
    counts = tuple(int(mesh[key]) for key in ("nx", "ny", "nz"))
    lengths = tuple(float(mesh[key]) for key in ("width", "height", "depth"))
    origin = tuple(float(value) for value in mesh.get("origin", (0.0, 0.0, 0.0)))
    if min(counts) <= 0 or any(not math.isfinite(v) or v <= 0.0 for v in lengths):
        raise ValueError("mesh counts and dimensions must be positive")
    if any(not math.isfinite(v) for v in origin):
        raise ValueError("mesh origin must be finite")
    return counts, lengths, origin


def _density(case: dict, density_path: Path | None) -> tuple[np.ndarray, str | None]:
    (nx, ny, nz), lengths, origin = _mesh(case)
    if density_path is None:
        value = float(case["optimization"]["volume_fraction"])
        if not math.isfinite(value) or not 0.0 <= value <= 1.0:
            raise ValueError("initial uniform density must lie in [0, 1]")
        return np.full((nz, ny, nx), value, dtype=np.float64), None

    grid = read_vtu_density_3d(density_path)
    if (grid.nx, grid.ny, grid.nz) != (nx, ny, nz):
        raise ValueError("density VTU cell counts do not match the case mesh")
    expected_spacing = tuple(length / count for length, count in zip(lengths, (nx, ny, nz)))
    scale = max(1.0, *(abs(v) for v in (*origin, *expected_spacing)))
    tolerance = 1e-10 * scale
    if (any(abs(a - b) > tolerance for a, b in zip(grid.origin, origin)) or
            any(abs(a - b) > tolerance for a, b in zip(grid.spacing, expected_spacing))):
        raise ValueError("density VTU coordinates do not match the case mesh")
    values = np.asarray(grid.density, dtype=np.float64)
    if not np.all(np.isfinite(values)) or np.any(values < 0.0) or np.any(values > 1.0):
        raise ValueError("density VTU values must be finite and in [0, 1]")
    digest = hashlib.sha256(density_path.read_bytes()).hexdigest()
    return values, digest


def _element_matrices(spacing: tuple[float, float, float], source: float
                      ) -> tuple[np.ndarray, np.ndarray]:
    """Return unit-conductivity Q1 stiffness and uniform-source vector."""
    dx, dy, dz = spacing
    stiffness = np.zeros((8, 8), dtype=np.float64)
    load = np.zeros(8, dtype=np.float64)
    det_jacobian = dx * dy * dz
    for xi in _GAUSS:
        for eta in _GAUSS:
            for zeta in _GAUSS:
                point = (xi, eta, zeta)
                shape = np.empty(8, dtype=np.float64)
                gradients = np.empty((8, 3), dtype=np.float64)
                for node, corner in enumerate(_CORNERS):
                    factors = [point[axis] if corner[axis] else 1.0 - point[axis]
                               for axis in range(3)]
                    shape[node] = math.prod(factors)
                    for axis in range(3):
                        derivative = 1.0 if corner[axis] else -1.0
                        for other in range(3):
                            if other != axis:
                                derivative *= factors[other]
                        gradients[node, axis] = derivative / (dx, dy, dz)[axis]
                weight = det_jacobian / 8.0  # 2×2×2 Gauss weights map to [0,1]^3.
                stiffness += (gradients @ gradients.T) * weight
                load += source * shape * weight
    return stiffness, load


def solve(case: dict, density: np.ndarray) -> dict:
    (nx, ny, nz), lengths, origin = _mesh(case)
    if density.shape != (nz, ny, nx):
        raise ValueError(f"density shape {density.shape} does not match {(nz, ny, nx)}")
    resolved = case.get("resolved", {})
    material = case["material"]
    load_spec = case["load"]
    optimization = resolved.get("optimization", case.get("optimization", {}))
    conductivity_solid = float(material["thermal_conductivity"])
    conductivity_floor = float(optimization.get("minimum_stiffness_ratio", 1e-3))
    penalty = float(optimization.get("penalty", 3.0))
    source = float(load_spec["heat_source"])
    if not math.isfinite(conductivity_solid) or conductivity_solid <= 0.0:
        raise ValueError("solid thermal conductivity must be positive")
    if not math.isfinite(conductivity_floor) or not 0.0 <= conductivity_floor <= 1.0:
        raise ValueError("minimum conductivity ratio must lie in [0, 1]")
    if not math.isfinite(penalty) or penalty <= 0.0:
        raise ValueError("SIMP penalty must be positive")
    if not math.isfinite(source) or source < 0.0:
        raise ValueError("uniform heat source must be finite and nonnegative")

    # This reference contract is uniform volumetric source, one zero-temperature
    # full-face sink at x_min, and insulated remainder of the boundary.
    sink = resolved.get("load", {}).get("sink", load_spec.get("sink", {}))
    sink_face = sink.get("face", "x_min")
    if sink_face != "x_min":
        raise ValueError("reference supports only a full x_min isothermal sink")
    sink_y = sink.get("center_y", 0.5), sink.get("width_y", 1.0)
    sink_z = sink.get("center_z", 0.5), sink.get("width_z", 1.0)
    if (sink_y != (0.5, 1.0) or sink_z != (0.5, 1.0)):
        raise ValueError("reference requires a full-face x_min sink")

    dx, dy, dz = (length / count for length, count in zip(lengths, (nx, ny, nz)))
    element, element_load = _element_matrices((dx, dy, dz), source)
    stiffness_ratio = conductivity_floor + (1.0 - conductivity_floor) * density.ravel() ** penalty
    coefficients = conductivity_solid * stiffness_ratio

    kz, jy, ix = np.indices((nz, ny, nx), dtype=np.int64)
    cells = np.stack((ix.ravel(), jy.ravel(), kz.ravel()), axis=1)
    cell_nodes_xyz = cells[:, None, :] + _CORNERS[None, :, :]
    node_ids = ((cell_nodes_xyz[:, :, 2] * (ny + 1) + cell_nodes_xyz[:, :, 1])
                * (nx + 1) + cell_nodes_xyz[:, :, 0])
    rows = np.repeat(node_ids, 8, axis=1).ravel()
    cols = np.tile(node_ids, (1, 8)).ravel()
    vals = (coefficients[:, None, None] * element[None, :, :]).ravel()
    dof_count = (nx + 1) * (ny + 1) * (nz + 1)
    matrix = coo_matrix((vals, (rows, cols)), shape=(dof_count, dof_count)).tocsr()
    matrix.sum_duplicates()
    rhs = np.zeros(dof_count, dtype=np.float64)
    np.add.at(rhs, node_ids.ravel(), np.tile(element_load, node_ids.shape[0]))

    # All nodes on x_min have zero temperature; every other external face is insulated.
    sink_nodes = np.arange((ny + 1) * (nz + 1), dtype=np.int64) * (nx + 1)
    is_sink = np.zeros(dof_count, dtype=bool)
    is_sink[sink_nodes] = True
    free = np.flatnonzero(~is_sink)
    temperature = np.zeros(dof_count, dtype=np.float64)
    temperature[free] = spsolve(matrix[free][:, free], rhs[free])
    if not np.all(np.isfinite(temperature)):
        raise ArithmeticError("sparse solve returned non-finite temperatures")
    residual = matrix @ temperature - rhs
    free_residual = float(np.linalg.norm(residual[free]) /
                          max(float(np.linalg.norm(rhs[free])), np.finfo(float).tiny))
    generated_heat = float(np.sum(rhs))
    sink_heat_rate = float(-np.sum(residual[sink_nodes]))
    heat_imbalance = abs(generated_heat - sink_heat_rate) / max(
        abs(generated_heat), np.finfo(float).tiny)
    return {
        "thermal_compliance": float(rhs @ temperature),
        "maximum_temperature": float(np.max(temperature)),
        "global_dofs": dof_count,
        "free_dofs": int(free.size),
        "sink_dofs": int(sink_nodes.size),
        "integrated_generated_heat": generated_heat,
        "sink_heat_rate": sink_heat_rate,
        "relative_free_residual": free_residual,
        "relative_heat_imbalance": heat_imbalance,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("--density-field", type=Path,
                        help="optimized density VTU; defaults to uniform initial field")
    parser.add_argument("--run-summary", type=Path,
                        help="optional TO_D2 run.json for response comparison")
    parser.add_argument("--phase", choices=("initial", "final"), default="final")
    parser.add_argument("--tolerance", type=float, default=2e-6)
    parser.add_argument("--output", type=Path, help="optional JSON output file")
    args = parser.parse_args()
    try:
        case = json.loads(args.case.read_text(encoding="utf-8"))
        if case.get("physics") != "heat" or case.get("dimension") != 3:
            parser.error("reference requires a 3D heat case")
        if case.get("response", {}).get("type", "thermal_compliance") != "thermal_compliance":
            parser.error("reference supports thermal_compliance only")
        if case.get("load", {}).get("cases") or case.get("load", {}).get("source_regions"):
            parser.error("reference supports one uniform source field")
        density, digest = _density(case, args.density_field)
        result = solve(case, density)
        result.update({
            "schema_version": 1,
            "reference": "independent_numpy_scipy_q1_3d_heat",
            "case": case["name"],
            "mesh": [case["mesh"]["nx"], case["mesh"]["ny"], case["mesh"]["nz"]],
            "density_mean": float(np.mean(density)),
            "density_field_sha256": digest,
            "comparison": "not requested",
        })
        if args.run_summary:
            summary = json.loads(args.run_summary.read_text(encoding="utf-8"))
            run = summary.get("run", {})
            key = f"{args.phase}_thermal_compliance"
            if key not in run:
                parser.error(f"run summary does not contain {key}")
            expected = float(run[key])
            error = abs(result["thermal_compliance"] - expected) / max(
                abs(expected), np.finfo(float).tiny)
            if not math.isfinite(args.tolerance) or args.tolerance <= 0.0:
                parser.error("comparison tolerance must be finite and positive")
            result["comparison"] = {
                "phase": args.phase,
                "to_d2_thermal_compliance": expected,
                "relative_error": error,
                "tolerance": args.tolerance,
                "status": "pass" if error <= args.tolerance else "fail",
            }
            if error > args.tolerance:
                parser.error(f"independent response differs by {error:.3e}")
        serialized = json.dumps(result, indent=2, sort_keys=True) + "\n"
        if args.output:
            args.output.parent.mkdir(parents=True, exist_ok=True)
            args.output.write_text(serialized, encoding="utf-8")
        else:
            print(serialized, end="")
    except (ArithmeticError, OSError, ValueError, KeyError) as error:
        parser.error(str(error))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

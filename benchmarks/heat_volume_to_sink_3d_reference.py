#!/usr/bin/env python3
"""Independent sparse Q1 reference for a 3D heat volume-to-sink case.

The scalar hexahedral assembly and solve are independent of TO_D2. The shared
VTU reader is used only to decode and validate its structured cell-density
field. Dependencies: NumPy and SciPy (benchmarks/reference-requirements.txt).
"""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import LinearOperator, cg, spsolve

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

    if density_path.suffix.lower() == ".csv":
        values = np.full((nz, ny, nx), np.nan)
        spacing = tuple(length / count for length, count in zip(lengths, (nx, ny, nz)))
        with density_path.open(newline="", encoding="utf-8") as stream:
            for row in csv.DictReader(stream):
                point = tuple(float(row[k]) for k in ("x", "y", "z"))
                index = tuple(round((p - o) / h - 0.5)
                              for p, o, h in zip(point, origin, spacing))
                if any(i < 0 or i >= n or abs(p - (o + (i + 0.5) * h)) > 1e-10
                       for i, n, p, o, h in zip(index, (nx, ny, nz), point, origin, spacing)):
                    raise ValueError("density CSV coordinate is off the case grid")
                i, j, k = index
                if not np.isnan(values[k, j, i]):
                    raise ValueError("duplicate density CSV cell")
                value = float(row["density"])
                if not math.isfinite(value) or not 0 <= value <= 1:
                    raise ValueError("density CSV values must be finite and in [0, 1]")
                values[k, j, i] = value
        if not np.all(np.isfinite(values)):
            raise ValueError("density CSV is incomplete")
        return values, hashlib.sha256(density_path.read_bytes()).hexdigest()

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


def _sink_axis_nodes(count: int, bounds: list[float]) -> np.ndarray:
    lower, upper = map(float, bounds)
    if not (0 <= lower < upper <= 1):
        raise ValueError("sink bounds must be ordered within [0, 1]")
    cells = [i for i in range(count) if lower <= (i + 0.5) / count <= upper]
    if not cells:
        cells = [min(count - 1, int(0.5 * (lower + upper) * count))]
    return np.asarray(sorted({node for i in cells for node in (i, i + 1)}))


def solve(case: dict, density: np.ndarray, material_scales=None, solid_mask=None,
          with_gradient=False, cell_sources=None, linear_solver="direct") -> dict:
    (nx, ny, nz), lengths, origin = _mesh(case)
    if density.shape != (nz, ny, nx):
        raise ValueError(f"density shape {density.shape} does not match {(nz, ny, nx)}")
    resolved = case.get("resolved", {})
    material = case["material"]
    load_spec = case["load"]
    optimization = resolved.get("optimization", case.get("optimization", {}))
    conductivity_solid = float(material["thermal_conductivity"])
    conductivity_floor = float(optimization.get("minimum_conductivity_ratio",
                                               optimization.get("minimum_stiffness_ratio", 1e-3)))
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

    # The zero-temperature x_min patch selects faces by their cell centers.
    sink = resolved.get("load", {}).get("sink", load_spec.get("sink", {}))
    patch = load_spec.get("sink_patch_3d")
    if patch:
        if patch.get("face", "x_min") != "x_min":
            raise ValueError("reference supports only an x_min sink")
        y_nodes = _sink_axis_nodes(ny, patch["ranges"]["y"])
        z_nodes = _sink_axis_nodes(nz, patch["ranges"]["z"])
    else:
        if sink.get("face", "x_min") != "x_min":
            raise ValueError("reference supports only an x_min sink")
        sy, wy = sink.get("center_y", 0.5), sink.get("width_y", 1.0)
        sz, wz = sink.get("center_z", 0.5), sink.get("width_z", 1.0)
        y_nodes = _sink_axis_nodes(ny, [sy - wy / 2, sy + wy / 2])
        z_nodes = _sink_axis_nodes(nz, [sz - wz / 2, sz + wz / 2])

    dx, dy, dz = (length / count for length, count in zip(lengths, (nx, ny, nz)))
    element, element_load = _element_matrices((dx, dy, dz), source)
    stiffness_ratio = conductivity_floor + (1.0 - conductivity_floor) * density.ravel() ** penalty
    coefficients = conductivity_solid * stiffness_ratio
    if material_scales is not None:
        if material_scales.shape != density.shape or not np.all(np.isfinite(material_scales)) or np.any(material_scales <= 0):
            raise ValueError("material scales must be positive and match density shape")
        coefficients *= material_scales.ravel()
    if solid_mask is not None:
        if solid_mask.shape != density.shape or solid_mask.dtype != np.bool_:
            raise ValueError("solid mask must be boolean and match density shape")
        coefficients *= solid_mask.ravel()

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
    cell_loads = np.tile(element_load, (node_ids.shape[0], 1))
    if cell_sources is not None:
        cell_sources = np.asarray(cell_sources, dtype=float)
        if (cell_sources.shape != density.shape or not np.all(np.isfinite(cell_sources))
                or np.any(cell_sources < 0) or source <= 0 or load_spec.get("source_regions")):
            raise ValueError("cell sources must be nonnegative and match a uniform-source grid")
        cell_loads *= (cell_sources.ravel()/source)[:, None]
    response_weights = np.zeros_like(cell_loads)
    regions = load_spec.get("source_regions", [])
    constraints = [c for c in case.get("constraints", [])
                   if c.get("type") == "mean_temperature"]
    for xi in _GAUSS:
        for eta in _GAUSS:
            for zeta in _GAUSS:
                point = np.array((xi, eta, zeta))
                normalized = (cells + point) / np.array((nx, ny, nz))
                shape = np.prod(np.where(_CORNERS, point, 1 - point), axis=1)
                weight = dx * dy * dz / 8
                for region in regions:
                    bounds = np.array([region["bounds"][axis] for axis in "xyz"])
                    selected = np.all((normalized >= bounds[:, 0]) &
                                      (normalized <= bounds[:, 1]), axis=1)
                    cell_loads[selected] += float(region["intensity"]) * shape * weight
                for index, constraint in enumerate(constraints):
                    if index:
                        raise ValueError("reference supports one mean-temperature constraint")
                    region = constraint["region"]
                    lower = np.array([region[axis + "_min"] for axis in "xyz"])
                    upper = np.array([region[axis + "_max"] for axis in "xyz"])
                    selected = np.all((normalized >= lower) & (normalized <= upper), axis=1)
                    response_weights[selected] += shape * weight
    if solid_mask is not None:
        cell_loads *= solid_mask.ravel()[:, None]
    np.add.at(rhs, node_ids.ravel(), cell_loads.ravel())

    fluxes = load_spec.get("boundary_fluxes", {})
    if solid_mask is not None and fluxes:
        raise ValueError("full-face flux reference requires an uncut box")
    volume_heat = float(rhs.sum())
    for face, value in fluxes.items():
        if face not in {"x_max", "y_min", "y_max", "z_min", "z_max"} or not math.isfinite(value):
            raise ValueError("invalid heat flux face or value")
        axis = "xyz".index(face[0])
        side = int(face.endswith("max"))
        surface = cells[:, axis] == side * ((nx, ny, nz)[axis] - 1)
        nodes = node_ids[surface][:, _CORNERS[:, axis] == side]
        area = (dy * dz, dx * dz, dx * dy)[axis]
        np.add.at(rhs, nodes.ravel(), value * area / 4.0)

    sink_nodes = ((z_nodes[:, None] * (ny + 1) + y_nodes[None, :])
                  * (nx + 1)).ravel()
    is_sink = np.zeros(dof_count, dtype=bool)
    is_sink[sink_nodes] = True
    free = np.flatnonzero(~is_sink & (matrix.diagonal() > 0))
    temperature = np.zeros(dof_count, dtype=np.float64)
    reduced = matrix[free][:, free]
    if linear_solver == "direct":
        temperature[free] = spsolve(reduced, rhs[free])
    elif linear_solver == "cg_jacobi":
        diagonal = reduced.diagonal()
        preconditioner = LinearOperator(reduced.shape, matvec=lambda x: x/diagonal)
        temperature[free], info = cg(reduced, rhs[free], M=preconditioner,
                                     rtol=1e-11, atol=0., maxiter=10000)
        if info:
            raise ArithmeticError(f"Q1 CG failed with status {info}")
    else:
        raise ValueError("unknown Q1 reference solver")
    if not np.all(np.isfinite(temperature)):
        raise ArithmeticError("sparse solve returned non-finite temperatures")
    residual = matrix @ temperature - rhs
    free_residual = float(np.linalg.norm(residual[free]) /
                          max(float(np.linalg.norm(rhs[free])), np.finfo(float).tiny))
    generated_heat = float(np.sum(rhs))
    sink_heat_rate = float(-np.sum(residual[sink_nodes]))
    heat_imbalance = abs(generated_heat - sink_heat_rate) / max(
        abs(generated_heat), np.finfo(float).tiny)
    result = {
        "thermal_compliance": float(rhs @ temperature),
        "maximum_temperature": float(np.max(temperature)),
        "global_dofs": dof_count,
        "free_dofs": int(free.size),
        "sink_dofs": int(sink_nodes.size),
        "integrated_generated_heat": volume_heat,
        "prescribed_boundary_heat": generated_heat - volume_heat,
        "total_heat_input": generated_heat,
        "sink_heat_rate": sink_heat_rate,
        "relative_free_residual": free_residual,
        "relative_heat_imbalance": heat_imbalance,
    }
    if constraints:
        volume = float(response_weights.sum())
        if volume <= 0:
            raise ValueError("mean-temperature region contains no quadrature points")
        mean = float(np.sum(response_weights * temperature[node_ids]) / volume)
        result["mean_temperature"] = mean
        result["normalized_response_residual"] = (
            mean - constraints[0]["upper_bound"]) / constraints[0]["scale"]

    if with_gradient:
        energy = np.einsum("ij,jk,ik->i", temperature[node_ids], element, temperature[node_ids])
        derivative = conductivity_solid * (1 - conductivity_floor) * penalty * density**(penalty-1)
        if material_scales is not None:
            derivative *= material_scales
        if solid_mask is not None:
            derivative *= solid_mask
        result["gradient"] = -derivative * energy.reshape(density.shape)
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("--density-field", type=Path,
                        help="optimized density VTU; defaults to uniform initial field")
    parser.add_argument("--run-summary", type=Path,
                        help="optional TO_D2 run.json for response comparison")
    parser.add_argument("--history", type=Path,
                        help="optional native optimization history CSV for comparison")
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
        if args.run_summary and args.history:
            parser.error("select either --run-summary or --history")
        if args.run_summary or args.history:
            if args.history:
                with args.history.open(newline="", encoding="utf-8") as stream:
                    rows = list(csv.DictReader(stream))
                if not rows:
                    parser.error("history is empty")
                expected = float(rows[0 if args.phase == "initial" else -1]["objective"])
            else:
                summary = json.loads(args.run_summary.read_text(encoding="utf-8"))
                expected = float(summary["run"][f"{args.phase}_thermal_compliance"])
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

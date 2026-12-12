#!/usr/bin/env python3
"""Independent Q1 plane-strain reference for the 2D cantilever response case.

The sparse NumPy/SciPy assembler is separate from the C++/deal.II application.
It evaluates compliance and a downward point-displacement projection on a
frozen cellwise SIMP density field. Two traction representations are
available: ``row_selected`` preserves the superseded whole-cell load-row selection,
while ``exact_patch`` integrates over the physical patch specified in the
case. The application now uses the exact-patch integration.

Reading the final VTU uses the small repository VTU-to-cell-density reader;
the elasticity assembly, load vectors, solves, responses, residuals, and
reactions below are independently calculated.

Dependencies: NumPy, SciPy, VTK Python bindings for VTU input.
"""

from __future__ import annotations

import argparse
import base64
import json
import math
import struct
import zlib
from pathlib import Path
from typing import Any
from xml.etree import ElementTree as ET

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

def _shape(xi: float, eta: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Q1 shape values and parent-coordinate derivatives, BL/BR/TR/TL."""
    values = 0.25 * np.array([
        (1.0 - xi) * (1.0 - eta),
        (1.0 + xi) * (1.0 - eta),
        (1.0 + xi) * (1.0 + eta),
        (1.0 - xi) * (1.0 + eta),
    ])
    dxi = 0.25 * np.array([
        -(1.0 - eta), 1.0 - eta, 1.0 + eta, -(1.0 + eta),
    ])
    deta = 0.25 * np.array([
        -(1.0 - xi), -(1.0 + xi), 1.0 + xi, 1.0 - xi,
    ])
    return values, dxi, deta


def _unit_element_stiffness(hx: float, hy: float, poisson: float) -> np.ndarray:
    """Plane-strain Q1 stiffness at unit Young's modulus (2x2 Gauss)."""
    lam = poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson))
    mu = 1.0 / (2.0 * (1.0 + poisson))
    constitutive = np.array([
        [lam + 2.0 * mu, lam, 0.0],
        [lam, lam + 2.0 * mu, 0.0],
        [0.0, 0.0, mu],
    ])
    points = (-1.0 / math.sqrt(3.0), 1.0 / math.sqrt(3.0))
    stiffness = np.zeros((8, 8), dtype=np.float64)
    jacobian = hx * hy / 4.0
    for xi in points:
        for eta in points:
            _, dxi, deta = _shape(xi, eta)
            dndx = dxi * (2.0 / hx)
            dndy = deta * (2.0 / hy)
            b = np.zeros((3, 8), dtype=np.float64)
            for node in range(4):
                ux, uy = 2 * node, 2 * node + 1
                b[0, ux] = dndx[node]
                b[1, uy] = dndy[node]
                b[2, ux] = dndy[node]
                b[2, uy] = dndx[node]
            stiffness += b.T @ constitutive @ b * jacobian
    return stiffness


def _node_id(ix: int, iy: int, nx: int) -> int:
    return iy * (nx + 1) + ix


def _element_dofs(ix: int, iy: int, nx: int) -> np.ndarray:
    nodes = (
        _node_id(ix, iy, nx),
        _node_id(ix + 1, iy, nx),
        _node_id(ix + 1, iy + 1, nx),
        _node_id(ix, iy + 1, nx),
    )
    return np.asarray([dof for node in nodes for dof in (2 * node, 2 * node + 1)])


def _read_density_vtu(path: Path, nx: int, ny: int) -> np.ndarray:
    """Read deal.II's inline-compressed per-cell point density without VTK."""
    root = ET.parse(path).getroot()
    piece = root.find(".//Piece")
    if piece is None:
        raise ValueError("VTU has no UnstructuredGrid/Piece")
    cell_count = int(piece.attrib["NumberOfCells"])
    point_count = int(piece.attrib["NumberOfPoints"])
    if cell_count != nx * ny or point_count != 4 * cell_count:
        raise ValueError(
            f"expected {nx * ny} four-point Q1 output cells, got "
            f"{cell_count} cells and {point_count} points"
        )
    array = piece.find("./PointData/DataArray[@Name='density']")
    if array is None or array.attrib.get("format") != "binary":
        raise ValueError("VTU has no inline-binary PointData density array")
    encoded = "".join((array.text or "").split())
    first = base64.b64decode(encoded[:8])
    blocks = struct.unpack_from("<I", first)[0]
    header_bytes = 4 * (3 + blocks)
    header_chars = 4 * math.ceil(header_bytes / 3)
    header = base64.b64decode(encoded[:header_chars])
    sizes = struct.unpack("<" + "I" * (3 + blocks), header)
    _, block_size, last_size, *compressed_sizes = sizes
    payload = base64.b64decode(encoded[header_chars:])
    raw = bytearray()
    offset = 0
    for compressed_size in compressed_sizes:
        raw.extend(zlib.decompress(payload[offset:offset + compressed_size]))
        offset += compressed_size
    expected = (blocks - 1) * block_size + last_size
    if len(raw) != expected or len(raw) != 4 * cell_count * 4:
        raise ValueError("VTU density array has an unexpected byte count")
    values = np.frombuffer(raw, dtype="<f4").astype(np.float64)
    density = values.reshape(cell_count, 4).mean(axis=1).reshape(ny, nx)
    if not np.all(np.isfinite(density)) or np.any(density < -2e-6) or np.any(density > 1 + 2e-6):
        raise ValueError("VTU density values are nonfinite or outside [0, 1]")
    return np.clip(density, 0.0, 1.0)


def _load_vector(case: dict[str, Any], load_mode: str) -> tuple[np.ndarray, dict[str, Any]]:
    mesh, load = case["mesh"], case["load"]
    nx, ny = int(mesh["nx"]), int(mesh["ny"])
    width, height = float(mesh["width"]), float(mesh["height"])
    center_y = float(load["patch"]["center_y"])
    patch_width = float(load["patch"]["width_y"])
    traction = float(load["vertical_traction"])
    hx, hy = width / nx, height / ny
    rhs = np.zeros(2 * (nx + 1) * (ny + 1), dtype=np.float64)

    if load_mode == "row_selected":
        selected_rows = []
        for iy in range(ny):
            row_center = (iy + 0.5) / ny
            if abs(row_center - center_y) <= 0.5 * patch_width + 1e-12:
                selected_rows.append(iy)
        if not selected_rows:
            distances = [abs((iy + 0.5) / ny - center_y) for iy in range(ny)]
            closest = min(distances)
            selected_rows = [iy for iy, distance in enumerate(distances)
                             if abs(distance - closest) <= 1e-12]
        for iy in selected_rows:
            lower, upper = iy * hy, (iy + 1) * hy
            for y, weight in ((lower + hy * (0.5 - 1.0 / (2.0 * math.sqrt(3.0))),
                               hy / 2.0),
                              (lower + hy * (0.5 + 1.0 / (2.0 * math.sqrt(3.0))),
                               hy / 2.0)):
                eta = 2.0 * (y - lower) / hy - 1.0
                shape, _, _ = _shape(1.0, eta)
                bottom = _node_id(nx, iy, nx)
                top = _node_id(nx, iy + 1, nx)
                rhs[2 * bottom + 1] += traction * shape[1] * weight
                rhs[2 * top + 1] += traction * shape[2] * weight
        physical_length = len(selected_rows) * hy
    else:
        patch_lower = height * (center_y - 0.5 * patch_width)
        patch_upper = height * (center_y + 0.5 * patch_width)
        selected_rows = []
        for iy in range(ny):
            cell_lower, cell_upper = iy * hy, (iy + 1) * hy
            lower = max(cell_lower, patch_lower)
            upper = min(cell_upper, patch_upper)
            if upper <= lower:
                continue
            selected_rows.append(iy)
            # Exact integrals of the two linear Q1 edge shape functions.
            bottom_integral = (
                (cell_upper - lower) ** 2 - (cell_upper - upper) ** 2
            ) / (2.0 * hy)
            top_integral = (
                (upper - cell_lower) ** 2 - (lower - cell_lower) ** 2
            ) / (2.0 * hy)
            bottom = _node_id(nx, iy, nx)
            top = _node_id(nx, iy + 1, nx)
            rhs[2 * bottom + 1] += traction * bottom_integral
            rhs[2 * top + 1] += traction * top_integral
        physical_length = patch_upper - patch_lower

    return rhs, {
        "load_mode": load_mode,
        "selected_row_indices_zero_based": selected_rows,
        "integrated_traction_length": physical_length,
        "total_applied_vertical_force": float(rhs[1::2].sum()),
    }


def solve_q1_cantilever(
    case: dict[str, Any], density: np.ndarray, *, load_mode: str,
) -> dict[str, Any]:
    """Independent assembled Q1 plane-strain response on one fixed field."""
    mesh, material, optimization = case["mesh"], case["material"], case["optimization"]
    nx, ny = int(mesh["nx"]), int(mesh["ny"])
    width, height = float(mesh["width"]), float(mesh["height"])
    young = float(material["young_modulus"])
    poisson = float(material["poisson_ratio"])
    penalty = float(optimization.get("penalty", 3.0))
    minimum_ratio = float(optimization.get("minimum_stiffness_ratio", 1e-3))
    rho = np.asarray(density, dtype=np.float64)
    if rho.shape != (ny, nx):
        raise ValueError(f"density shape must be {(ny, nx)}, got {rho.shape}")
    if not np.all(np.isfinite(rho)) or np.any(rho < 0.0) or np.any(rho > 1.0):
        raise ValueError("density values must be finite and lie in [0, 1]")

    hx, hy = width / nx, height / ny
    nodes = (nx + 1) * (ny + 1)
    ndofs = 2 * nodes
    ke_unit = _unit_element_stiffness(hx, hy, poisson)
    row_indices: list[int] = []
    col_indices: list[int] = []
    values: list[float] = []
    for iy in range(ny):
        for ix in range(nx):
            dofs = _element_dofs(ix, iy, nx)
            e = minimum_ratio + (1.0 - minimum_ratio) * rho[iy, ix] ** penalty
            local = young * e * ke_unit
            row_indices.extend(np.repeat(dofs, 8).tolist())
            col_indices.extend(np.tile(dofs, 8).tolist())
            values.extend(local.ravel().tolist())
    stiffness = coo_matrix((values, (row_indices, col_indices)),
                           shape=(ndofs, ndofs)).tocsr()
    stiffness.sum_duplicates()
    rhs, load_metadata = _load_vector(case, load_mode)

    fixed = np.asarray([
        dof for iy in range(ny + 1)
        for dof in (2 * _node_id(0, iy, nx), 2 * _node_id(0, iy, nx) + 1)
    ], dtype=np.int64)
    free_mask = np.ones(ndofs, dtype=bool)
    free_mask[fixed] = False
    free = np.flatnonzero(free_mask)
    displacement = np.zeros(ndofs, dtype=np.float64)
    displacement[free] = spsolve(stiffness[free][:, free], rhs[free])

    residual = stiffness @ displacement - rhs
    free_residual = residual[free]
    relative_free_residual = float(
        np.linalg.norm(free_residual) / max(1.0, np.linalg.norm(rhs[free]))
    )
    vertical_reaction = float(residual[fixed[fixed % 2 == 1]].sum())
    horizontal_reaction = float(residual[fixed[fixed % 2 == 0]].sum())
    applied_vertical = float(rhs[1::2].sum())
    force_imbalance = abs(vertical_reaction + applied_vertical) / max(
        1.0, abs(applied_vertical)
    )

    point = case["constraints"][0]["point"]
    direction = np.asarray(case["constraints"][0]["direction"], dtype=np.float64)
    direction /= np.linalg.norm(direction)
    x, y = float(point["x"]) * width, float(point["y"]) * height
    ix = min(nx - 1, int(math.floor(x / hx)))
    iy = min(ny - 1, int(math.floor(y / hy)))
    xi = 2.0 * (x - ix * hx) / hx - 1.0
    eta = 2.0 * (y - iy * hy) / hy - 1.0
    shape, _, _ = _shape(xi, eta)
    local_u = displacement[_element_dofs(ix, iy, nx)].reshape(4, 2)
    point_u = shape @ local_u
    projection = float(direction @ point_u)
    compliance = float(rhs @ displacement)

    return {
        "load": load_metadata,
        "nx": nx,
        "ny": ny,
        "analysis_degrees_of_freedom": int(ndofs),
        "free_degrees_of_freedom": int(free.size),
        "density_volume_fraction": float(rho.mean()),
        "compliance": compliance,
        "point_normalized": {"x": float(point["x"]), "y": float(point["y"])},
        "point_physical": {"x": x, "y": y},
        "point_displacement": [float(point_u[0]), float(point_u[1])],
        "projection_direction_unit": direction.tolist(),
        "displacement_projection": projection,
        "relative_free_residual": relative_free_residual,
        "applied_vertical_force": applied_vertical,
        "vertical_support_reaction": vertical_reaction,
        "relative_vertical_force_imbalance": float(force_imbalance),
        "horizontal_support_reaction": horizontal_reaction,
    }


def evaluate(case_path: Path, density_vtu: Path, application_summary_path: Path) -> dict[str, Any]:
    case = json.loads(case_path.read_text(encoding="utf-8"))
    summary = json.loads(application_summary_path.read_text(encoding="utf-8"))
    nx, ny = int(case["mesh"]["nx"]), int(case["mesh"]["ny"])
    density_final = _read_density_vtu(density_vtu, nx, ny)
    initial = np.full((ny, nx), float(case["optimization"]["volume_fraction"]))
    results: dict[str, Any] = {
        "schema_version": 1,
        "reference": "independent_numpy_scipy_q1_plane_strain",
        "classification": "internal adaptation; not a literature reproduction",
        "case": case["name"],
        "application_summary": summary,
        "density_source": str(density_vtu),
        "comparison": {},
    }
    app_initial_constraint = summary["response_constraints"][0]["initial"]
    app_final_constraint = summary["response_constraints"][0]["final"]
    app_initial_compliance = summary["initial_objective"]
    app_final_compliance = summary["final_objective"]
    for mode in ("row_selected", "exact_patch"):
        initial_result = solve_q1_cantilever(case, initial, load_mode=mode)
        final_result = solve_q1_cantilever(case, density_final, load_mode=mode)
        app_load_model = mode == "row_selected"
        app_values = {
            "initial_compliance": app_initial_compliance,
            "final_compliance": app_final_compliance,
            "initial_displacement_projection": app_initial_constraint,
            "final_displacement_projection": app_final_constraint,
        }
        ref_values = {
            "initial_compliance": initial_result["compliance"],
            "final_compliance": final_result["compliance"],
            "initial_displacement_projection": initial_result["displacement_projection"],
            "final_displacement_projection": final_result["displacement_projection"],
        }
        comparison = {}
        for key, app_value in app_values.items():
            ref_value = ref_values[key]
            comparison[key] = {
                "application": float(app_value),
                "independent": float(ref_value),
                "absolute_difference": float(abs(app_value - ref_value)),
                "relative_difference": float(
                    abs(app_value - ref_value) / max(abs(app_value), 1e-14)
                ),
            }
        results["comparison"][mode] = {
            "initial": initial_result,
            "final": final_result,
            "application_comparison": comparison,
            "same_load_as_application": app_load_model,
        }
    return results


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=Path, required=True)
    parser.add_argument("--density-vtu", type=Path, required=True)
    parser.add_argument("--application-summary", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = evaluate(args.case, args.density_vtu, args.application_summary)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n",
                           encoding="utf-8")
    print(json.dumps(result["comparison"], indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

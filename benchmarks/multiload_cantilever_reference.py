#!/usr/bin/env python3
"""Independent Q1 plane-strain reference for a fixed-density 2D cantilever.

Assemble the bilinear quadrilateral stiffness directly with 2x2 Gauss
quadrature and solve each load case independently. This intentionally does not
import or call TO_D2 model code. It validates the initial uniform-density
responses for the two-load integration case; it is not a topology optimizer.

Requires NumPy and SciPy from ``benchmarks/reference-requirements.txt``.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


def _element_stiffness(dx: float, dy: float, young: float, poisson: float):
    lam = young * poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson))
    mu = young / (2.0 * (1.0 + poisson))
    constitutive = np.array(
        [[lam + 2.0 * mu, lam, 0.0],
         [lam, lam + 2.0 * mu, 0.0],
         [0.0, 0.0, mu]],
        dtype=np.float64,
    )
    points = (-1.0 / np.sqrt(3.0), 1.0 / np.sqrt(3.0))
    matrix = np.zeros((8, 8), dtype=np.float64)
    jacobian_determinant = dx * dy / 4.0
    for xi in points:
        for eta in points:
            dxi = 0.25 * np.array(
                [-(1.0 - eta), 1.0 - eta, -(1.0 + eta), 1.0 + eta]
            )
            deta = 0.25 * np.array(
                [-(1.0 - xi), -(1.0 + xi), 1.0 - xi, 1.0 + xi]
            )
            dndx = dxi * 2.0 / dx
            dndy = deta * 2.0 / dy
            strain = np.zeros((3, 8), dtype=np.float64)
            for node in range(4):
                ux, uy = 2 * node, 2 * node + 1
                strain[0, ux] = dndx[node]
                strain[1, uy] = dndy[node]
                strain[2, ux] = dndy[node]
                strain[2, uy] = dndx[node]
            matrix += strain.T @ constitutive @ strain * jacobian_determinant
    return matrix


def solve_load_case(case: dict, load_case: dict, density: float) -> float:
    nx, ny = int(case["mesh"]["nx"]), int(case["mesh"]["ny"])
    width, height = float(case["mesh"]["width"]), float(case["mesh"]["height"])
    dx, dy = width / nx, height / ny
    material = case["material"]
    young = float(material["young_modulus"])
    poisson = float(material["poisson_ratio"])
    opt = case["optimization"]
    floor = float(opt.get("minimum_stiffness_ratio", 1e-3))
    penalty = float(opt.get("penalty", 3.0))
    cell_young = floor * young + (young - floor * young) * density**penalty
    element = _element_stiffness(dx, dy, cell_young, poisson)

    n_nodes = (nx + 1) * (ny + 1)
    n_dofs = 2 * n_nodes
    rows: list[int] = []
    columns: list[int] = []
    values: list[float] = []
    for j in range(ny):
        for i in range(nx):
            n0 = j * (nx + 1) + i
            nodes = (n0, n0 + 1, n0 + nx + 1, n0 + nx + 2)
            dofs = np.asarray([d for node in nodes for d in (2 * node, 2 * node + 1)])
            rows.extend(np.repeat(dofs, 8).tolist())
            columns.extend(np.tile(dofs, 8).tolist())
            values.extend(element.ravel().tolist())
    stiffness = coo_matrix((values, (rows, columns)), shape=(n_dofs, n_dofs)).tocsr()

    rhs = np.zeros(n_dofs, dtype=np.float64)
    patch = load_case["patch"]
    center, patch_width = float(patch["center_y"]), float(patch["width_y"])
    traction = float(load_case["vertical_traction"])
    selected_rows = [j for j in range(ny)
                     if abs((j + 0.5) / ny - center) <= 0.5 * patch_width + 1e-12]
    if not selected_rows:
        distances = [abs((j + 0.5) / ny - center) for j in range(ny)]
        closest = min(distances)
        selected_rows = [j for j, distance in enumerate(distances)
                         if abs(distance - closest) <= 1e-12]
    for j in selected_rows:
        bottom_right = j * (nx + 1) + nx
        top_right = (j + 1) * (nx + 1) + nx
        rhs[2 * bottom_right + 1] += traction * dy / 2.0
        rhs[2 * top_right + 1] += traction * dy / 2.0

    fixed = np.asarray(
        [dof for j in range(ny + 1) for dof in (2 * j * (nx + 1),
                                                 2 * j * (nx + 1) + 1)],
        dtype=np.int64,
    )
    free = np.setdiff1d(np.arange(n_dofs, dtype=np.int64), fixed)
    displacement = np.zeros(n_dofs, dtype=np.float64)
    displacement[free] = spsolve(stiffness[free][:, free], rhs[free])
    return float(rhs @ displacement)


def evaluate(case_path: Path, density: float) -> dict:
    case = json.loads(case_path.read_text(encoding="utf-8"))
    if (case.get("physics") != "elasticity" or case.get("dimension") != 2 or
            case.get("response", {}).get("type") != "compliance" or
            case.get("optimization", {}).get("material_interpolation", "SIMP") != "SIMP"):
        raise ValueError("reference accepts only 2D SIMP elasticity compliance cases")
    load_cases = case.get("load", {}).get("cases", [])
    if len(load_cases) < 2:
        raise ValueError("reference requires at least two declared load cases")
    if not (0.0 < density <= 1.0):
        raise ValueError("uniform density must lie in (0, 1]")
    responses = []
    for load_case in load_cases:
        responses.append({
            "name": load_case["name"],
            "weight": float(load_case["weight"]),
            "compliance": solve_load_case(case, load_case, density),
        })
    aggregate = sum(item["weight"] * item["compliance"] for item in responses)
    return {
        "reference": "independent_q1_plane_strain_sparse_fem",
        "case": case["name"],
        "mesh": [int(case["mesh"]["nx"]), int(case["mesh"]["ny"])],
        "uniform_density": density,
        "per_load_case": responses,
        "weighted_compliance": aggregate,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("--density", type=float,
                        help="uniform design density; defaults to case volume fraction")
    parser.add_argument("--optimization-summary", type=Path,
                        help="optional TO_D2 optimization JSON to compare initial responses")
    parser.add_argument("--tolerance", type=float, default=2e-6)
    args = parser.parse_args()
    case_data = json.loads(args.case.read_text(encoding="utf-8"))
    density = args.density
    if density is None:
        density = float(case_data["optimization"]["volume_fraction"])
    result = evaluate(args.case, density)
    result["comparison"] = "not requested"
    if args.optimization_summary:
        summary = json.loads(args.optimization_summary.read_text(encoding="utf-8"))
        observed = summary.get("load_case_responses", [])
        by_name = {item["name"]: item for item in observed}
        errors = []
        for item in result["per_load_case"]:
            if item["name"] not in by_name:
                raise SystemExit(f"missing TO_D2 load response: {item['name']}")
            expected = float(by_name[item["name"]]["initial_compliance"])
            relative = abs(expected - item["compliance"]) / max(1.0, abs(expected))
            errors.append(relative)
            if relative > args.tolerance:
                raise SystemExit(
                    f"{item['name']} reference mismatch: FE={item['compliance']:.16g}, "
                    f"TO_D2={expected:.16g}, relative error={relative:.3e}"
                )
        weighted_initial = float(summary["initial_objective"])
        aggregate_error = abs(weighted_initial - result["weighted_compliance"]) / max(
            1.0, abs(weighted_initial)
        )
        if aggregate_error > args.tolerance:
            raise SystemExit(
                f"weighted reference mismatch: FE={result['weighted_compliance']:.16g}, "
                f"TO_D2={weighted_initial:.16g}, relative error={aggregate_error:.3e}"
            )
        result["comparison"] = {
            "status": "pass",
            "per_load_case_max_relative_error": max(errors, default=0.0),
            "weighted_compliance_relative_error": aggregate_error,
            "tolerance": args.tolerance,
        }
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

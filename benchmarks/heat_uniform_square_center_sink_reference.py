#!/usr/bin/env python3
"""Independent Q1 FEM reference for the frozen 2D square heat-sink case.

This module intentionally does not import TO_D2 code. It assembles a scalar
steady conduction problem on a regular unit-square mesh using NumPy and SciPy.
See ``heat-uniform-square-center-sink-reference-protocol.md`` for the contract,
scope, limitations, and comparison gates.

Dependencies: Python 3, NumPy >= 2.0, SciPy >= 1.14 (see
``benchmarks/reference-requirements.txt``). Example, from the repository root::

    build/reference-venv/bin/python benchmarks/heat_uniform_square_center_sink_reference.py \
      --output benchmarks/run-output/heat-center-sink-reference-initial.json

The default design is the uniform initial density 0.1. To solve a saved cell
density field, pass a NumPy ``.npy`` array of shape ``(ny, nx)`` in row-major
``[y, x]`` order, with density values in [0, 1]::

    build/reference-venv/bin/python benchmarks/heat_uniform_square_center_sink_reference.py \
      --density-npy path/to/physical-density.npy --output reference.json

The optional temperature output is a ``(ny + 1, nx + 1)`` array indexed
``[y_node, x_node]``. The script emits JSON response, residual, and heat-balance
metrics. It does not optimize density, parse VTU files, or claim a literature
reproduction.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
import sys
from pathlib import Path

import numpy as np
import scipy
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


CONTRACT = {
    "physics": "steady_2d_heat_conduction",
    "domain": {"origin": [0.0, 0.0], "width": 1.0, "height": 1.0},
    "mesh_cells": {"nx": 80, "ny": 80},
    "finite_element": "Q1 rectangular bilinear elements",
    "volume_quadrature": "2x2 Gauss-Legendre",
    "source": {"type": "uniform volumetric", "value": 1.0},
    "sink": {
        "edge": "x_min",
        "temperature": 0.0,
        "center_y_normalized": 0.5,
        "width_y_normalized": 0.05,
        "face_selection": "face center in closed normalized interval",
    },
    "other_boundary_faces": "insulated (homogeneous Neumann)",
    "material": {
        "solid_conductivity": 1.0,
        "minimum_conductivity": 0.001,
        "interpolation": "k = k_min + (k_s - k_min) * rho^3",
    },
    "response": "thermal_compliance = F^T u",
}


def _cell_density(nx: int, ny: int, density_path: Path | None) -> tuple[np.ndarray, str]:
    if density_path is None:
        return np.full((ny, nx), 0.1, dtype=np.float64), "uniform_initial_density"
    raw = np.load(density_path, allow_pickle=False)
    if raw.shape != (ny, nx):
        raise ValueError(
            f"density array must have shape {(ny, nx)} in [y, x] order; got {raw.shape}"
        )
    density = np.asarray(raw, dtype=np.float64)
    if not np.all(np.isfinite(density)):
        raise ValueError("density array contains a non-finite value")
    if np.any(density < 0.0) or np.any(density > 1.0):
        raise ValueError("density values must lie in [0, 1]")
    return density.copy(), str(density_path)


def _assemble(nx: int, ny: int, density: np.ndarray, material_scales=None):
    """Assemble K and F with independent tensor-product Q1 element routines."""
    n_nodes_x = nx + 1
    n_dofs = n_nodes_x * (ny + 1)
    hx, hy = 1.0 / nx, 1.0 / ny
    k_s, k_min, penalty = 1.0, 0.001, 3.0

    # Two-point Gauss-Legendre rule on [-1, 1], matching the declared Q1
    # reference quadrature. Tensor-product points/weights are formed explicitly.
    gauss = (-1.0 / np.sqrt(3.0), 1.0 / np.sqrt(3.0))
    triplets_i: list[int] = []
    triplets_j: list[int] = []
    triplets_v: list[float] = []
    rhs = np.zeros(n_dofs, dtype=np.float64)

    for j in range(ny):
        y0 = j * hy
        for i in range(nx):
            x0 = i * hx
            # Local order is lower-left, lower-right, upper-right, upper-left.
            nodes = np.array(
                [j * n_nodes_x + i,
                 j * n_nodes_x + i + 1,
                 (j + 1) * n_nodes_x + i + 1,
                 (j + 1) * n_nodes_x + i],
                dtype=np.int64,
            )
            rho = density[j, i]
            conductivity = k_min + (k_s - k_min) * rho**penalty
            if material_scales is not None:
                conductivity *= material_scales[j, i]
            ke = np.zeros((4, 4), dtype=np.float64)
            fe = np.zeros(4, dtype=np.float64)
            jacobian = hx * hy / 4.0

            for xi in gauss:
                for eta in gauss:
                    shape = 0.25 * np.array(
                        [(1.0 - xi) * (1.0 - eta),
                         (1.0 + xi) * (1.0 - eta),
                         (1.0 + xi) * (1.0 + eta),
                         (1.0 - xi) * (1.0 + eta)],
                        dtype=np.float64,
                    )
                    dshape_dxi = 0.25 * np.array(
                        [-(1.0 - eta), 1.0 - eta, 1.0 + eta, -(1.0 + eta)],
                        dtype=np.float64,
                    )
                    dshape_deta = 0.25 * np.array(
                        [-(1.0 - xi), -(1.0 + xi), 1.0 + xi, 1.0 - xi],
                        dtype=np.float64,
                    )
                    gradients = np.column_stack((dshape_dxi * (2.0 / hx),
                                                 dshape_deta * (2.0 / hy)))
                    weight = jacobian  # Gauss weights are both one.
                    ke += conductivity * (gradients @ gradients.T) * weight
                    fe += shape * weight  # Uniform source q=1.

            for a in range(4):
                rhs[nodes[a]] += fe[a]
                for b in range(4):
                    triplets_i.append(int(nodes[a]))
                    triplets_j.append(int(nodes[b]))
                    triplets_v.append(float(ke[a, b]))

    matrix = coo_matrix((triplets_v, (triplets_i, triplets_j)),
                        shape=(n_dofs, n_dofs), dtype=np.float64).tocsr()
    return matrix, rhs


def _sink_dofs(nx: int, ny: int) -> np.ndarray:
    """Apply the repository's face-center patch selection on x_min."""
    hy = 1.0 / ny
    lower, upper = 0.5 - 0.5 * 0.05, 0.5 + 0.5 * 0.05
    selected_cells = [j for j in range(ny)
                      if lower <= (j + 0.5) * hy <= upper]
    # The frozen 80x80 grid selects four faces. Preserve the model's nearest
    # face fallback if this function is reused at a coarser resolution.
    if not selected_cells:
        nearest = min(ny - 1, max(0, int(np.floor(0.5 * ny))))
        selected_cells = [nearest]
    return np.array(sorted({j * (nx + 1) for j in selected_cells} |
                           {(j + 1) * (nx + 1) for j in selected_cells}),
                    dtype=np.int64)


def solve_reference(nx: int, ny: int, density_path: Path | None = None):
    if nx < 1 or ny < 1:
        raise ValueError("nx and ny must be positive")
    density, density_source = _cell_density(nx, ny, density_path)
    matrix, rhs = _assemble(nx, ny, density)
    sink = _sink_dofs(nx, ny)
    is_sink = np.zeros(rhs.size, dtype=bool)
    is_sink[sink] = True
    free = np.flatnonzero(~is_sink)

    solution = np.zeros(rhs.size, dtype=np.float64)
    solution[free] = spsolve(matrix[free][:, free], rhs[free])
    if not np.all(np.isfinite(solution)):
        raise ArithmeticError("linear solve returned non-finite temperatures")

    residual = matrix @ solution - rhs
    free_residual = float(np.linalg.norm(residual[free]) /
                          max(1.0, float(np.linalg.norm(rhs))))
    generated_heat = float(np.sum(rhs))
    sink_heat_rate = float(-np.sum(residual[sink]))
    heat_imbalance = abs(generated_heat - sink_heat_rate) / max(
        1.0, abs(generated_heat)
    )
    response = float(rhs @ solution)
    n_nodes_x = nx + 1
    nodal_temperature = solution.reshape((ny + 1, n_nodes_x))
    return {
        "schema_version": 1,
        "reference": "independent_numpy_scipy_q1_fem",
        "status": "fixed_density_pde_reference",
        "contract": {**CONTRACT,
                     "mesh_cells": {"nx": nx, "ny": ny}},
        "density": {
            "input": density_source,
            "shape_y_x": list(density.shape),
            "minimum": float(np.min(density)),
            "maximum": float(np.max(density)),
            "mean": float(np.mean(density)),
            "sha256": hashlib.sha256(density.astype("<f8", copy=False).tobytes()).hexdigest(),
        },
        "results": {
            "dofs": int(rhs.size),
            "free_dofs": int(free.size),
            "sink_dofs": int(sink.size),
            "thermal_compliance": response,
            "maximum_temperature": float(np.max(solution)),
            "free_relative_residual": free_residual,
            "generated_heat": generated_heat,
            "sink_heat_rate": sink_heat_rate,
            "relative_heat_imbalance": float(heat_imbalance),
            "linear_solver": "scipy.sparse.linalg.spsolve",
        },
        "environment": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
        "temperature_field_layout": "node array [y_node, x_node]; optional .npy output",
        "_temperature_field": nodal_temperature,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nx", type=int, default=80,
                        help="number of x cells (default: 80)")
    parser.add_argument("--ny", type=int, default=80,
                        help="number of y cells (default: 80)")
    parser.add_argument("--density-npy", type=Path,
                        help="optional (ny, nx) physical-density array")
    parser.add_argument("--output", type=Path,
                        help="write JSON to this path instead of stdout")
    parser.add_argument("--temperature-npy", type=Path,
                        help="optional path for the nodal temperature array")
    args = parser.parse_args()

    try:
        result = solve_reference(args.nx, args.ny, args.density_npy)
        temperature = result.pop("_temperature_field")
        if args.temperature_npy:
            args.temperature_npy.parent.mkdir(parents=True, exist_ok=True)
            np.save(args.temperature_npy, temperature, allow_pickle=False)
            result["artifacts"] = {"temperature_npy": str(args.temperature_npy)}
        serialized = json.dumps(result, indent=2, sort_keys=True) + "\n"
        if args.output:
            args.output.parent.mkdir(parents=True, exist_ok=True)
            args.output.write_text(serialized, encoding="utf-8")
        else:
            sys.stdout.write(serialized)
    except (ArithmeticError, OSError, ValueError) as error:
        parser.error(str(error))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

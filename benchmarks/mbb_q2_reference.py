"""Independent fixed-density Q2 plane-stress reference for half-MBB.

The evaluator assembles a tensor-product Q2 (nine-node) finite-element
operator with NumPy/SciPy. It reads cellwise design densities from a NumPy
array or the frozen Q2 VTU artifact. It does not call deal.II or TO_D2 model
code. The default case is the final field from
``cases/mbb-optimized-q2-60x20.json``.

Dependencies: NumPy and SciPy (see ``benchmarks/reference-requirements.txt``).
Reading a VTU additionally requires VTK Python bindings; alternatively pass a
``.npy`` cell-density array in ``[y, x]`` order.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


def _shape_1d(xi: float) -> tuple[np.ndarray, np.ndarray]:
    """Q2 Lagrange basis and derivative at nodes (-1, 0, 1)."""
    values = np.array([0.5 * xi * (xi - 1.0), 1.0 - xi * xi,
                       0.5 * xi * (xi + 1.0)])
    derivatives = np.array([xi - 0.5, -2.0 * xi, xi + 0.5])
    return values, derivatives


def _element_stiffness(hx: float, hy: float, young: float,
                       poisson: float, modulus_ratio: float) -> np.ndarray:
    """Integrate one Q2 plane-stress cell with 3x3 Gauss quadrature."""
    # 3-point Gauss-Legendre exactly integrates the Q2 stiffness products.
    points = (-np.sqrt(3.0 / 5.0), 0.0, np.sqrt(3.0 / 5.0))
    weights = (5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0)
    lam = young * poisson / (1.0 - poisson * poisson)
    mu = young / (2.0 * (1.0 + poisson))
    constitutive = modulus_ratio * np.array(
        [[lam + 2.0 * mu, lam, 0.0],
         [lam, lam + 2.0 * mu, 0.0],
         [0.0, 0.0, mu]], dtype=np.float64)
    stiffness = np.zeros((18, 18), dtype=np.float64)
    jacobian = hx * hy / 4.0
    for qx, wx in zip(points, weights):
        nx, dnx = _shape_1d(qx)
        for qy, wy in zip(points, weights):
            ny, dny = _shape_1d(qy)
            b = np.zeros((3, 18), dtype=np.float64)
            node = 0
            for ix in range(3):
                for iy in range(3):
                    dndx = dnx[ix] * ny[iy] * 2.0 / hx
                    dndy = nx[ix] * dny[iy] * 2.0 / hy
                    ux, uy = 2 * node, 2 * node + 1
                    b[0, ux] = dndx
                    b[1, uy] = dndy
                    b[2, ux] = dndy
                    b[2, uy] = dndx
                    node += 1
            stiffness += (b.T @ constitutive @ b) * (wx * wy * jacobian)
    return stiffness


def solve_half_mbb_q2(
    density: np.ndarray,
    *,
    width: float = 3.0,
    height: float = 1.0,
    young: float = 1.0,
    poisson: float = 0.3,
    penalty: float = 3.0,
    minimum_stiffness_ratio: float = 1e-9,
    point_force: float = -1.0,
) -> dict[str, float | int]:
    """Solve the frozen half-MBB Q2 density field and return audit metrics.

    ``density`` is indexed ``[iy, ix]`` and is constant per design cell.
    The model uses plane stress, horizontal displacement fixed on x=0,
    vertical displacement fixed at (width, height), and a vertical point load
    at (0, 0), matching the TO_D2 half-MBB Q2 case.
    """
    rho = np.asarray(density, dtype=np.float64)
    if rho.ndim != 2 or min(rho.shape) < 1:
        raise ValueError("density must be a non-empty [ny, nx] array")
    if not np.all(np.isfinite(rho)) or np.any(rho < 0.0) or np.any(rho > 1.0):
        raise ValueError("density values must be finite and in [0, 1]")
    nx, ny = rho.shape[1], rho.shape[0]
    if (not np.isfinite(width) or width <= 0.0 or
            not np.isfinite(height) or height <= 0.0 or
            not np.isfinite(young) or young <= 0.0 or
            not -1.0 < poisson < 1.0 or penalty <= 0.0 or
            not 0.0 < minimum_stiffness_ratio < 1.0 or point_force >= 0.0):
        raise ValueError("invalid half-MBB geometry, material, or load")

    nodes_y = 2 * ny + 1
    number_of_dofs = 2 * (2 * nx + 1) * nodes_y
    hx, hy = width / nx, height / ny
    entries_per_element = 18 * 18
    rows = np.empty(nx * ny * entries_per_element, dtype=np.int64)
    cols = np.empty_like(rows)
    data = np.empty(rows.size, dtype=np.float64)
    cursor = 0

    for ix in range(nx):
        for iy in range(ny):
            element_nodes = [
                (2 * ix + sx) * nodes_y + (2 * iy + sy)
                for sx in range(3) for sy in range(3)
            ]
            dofs = np.asarray(
                [2 * node + component for node in element_nodes
                 for component in range(2)], dtype=np.int64)
            local_ratio = minimum_stiffness_ratio + (1.0 - minimum_stiffness_ratio) * rho[iy, ix] ** penalty
            local = _element_stiffness(hx, hy, young, poisson, local_ratio)
            count = entries_per_element
            rows[cursor:cursor + count] = np.repeat(dofs, 18)
            cols[cursor:cursor + count] = np.tile(dofs, 18)
            data[cursor:cursor + count] = local.ravel()
            cursor += count

    matrix = coo_matrix((data, (rows, cols)),
                        shape=(number_of_dofs, number_of_dofs)).tocsr()
    matrix.sum_duplicates()
    force = np.zeros(number_of_dofs, dtype=np.float64)
    load_node = 0  # (x=0, y=0)
    force[2 * load_node + 1] = point_force

    fixed = []
    # All horizontal displacement DOFs on the left boundary are fixed.
    for iy in range(nodes_y):
        node = iy  # x-node index zero
        fixed.append(2 * node)
    # The upper-right vertical roller is the single Q2 node (x=width,y=height).
    upper_right = (2 * nx) * nodes_y + (2 * ny)
    fixed.append(2 * upper_right + 1)
    fixed = np.asarray(sorted(set(fixed)), dtype=np.int64)
    is_free = np.ones(number_of_dofs, dtype=bool)
    is_free[fixed] = False
    free = np.flatnonzero(is_free)

    displacement = np.zeros(number_of_dofs, dtype=np.float64)
    displacement[free] = spsolve(matrix[free, :][:, free], force[free])
    residual = matrix @ displacement - force
    compliance = float(force @ displacement)
    relative_free_residual = float(
        np.linalg.norm(residual[free]) / max(1.0, np.linalg.norm(force[free]))
    )
    vertical_reaction = float(np.sum(residual[fixed[fixed % 2 == 1]]))
    horizontal_reaction = float(np.sum(residual[fixed[fixed % 2 == 0]]))
    return {
        "nx": nx,
        "ny": ny,
        "degrees_of_freedom": number_of_dofs,
        "free_degrees_of_freedom": int(free.size),
        "compliance": compliance,
        "density_volume_fraction": float(rho.mean()),
        "relative_free_residual": relative_free_residual,
        "applied_vertical_force": float(point_force),
        "vertical_support_reaction": vertical_reaction,
        "relative_vertical_force_imbalance": float(
            abs(vertical_reaction + point_force) / max(1.0, abs(point_force))
        ),
        "horizontal_support_reaction": horizontal_reaction,
    }


def _read_density(path: Path, nx: int, ny: int) -> np.ndarray:
    if path.suffix.lower() == ".npy":
        density = np.load(path, allow_pickle=False)
    else:
        try:
            from extract_vtu_cell_density import extract
        except ImportError:
            from benchmarks.extract_vtu_cell_density import extract
        density = extract(path, nx, ny, 3.0, 1.0)
    if np.asarray(density).shape != (ny, nx):
        raise ValueError(f"expected density shape {(ny, nx)}, got {np.asarray(density).shape}")
    return np.asarray(density, dtype=np.float64)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("density", type=Path,
                        help="cell-density VTU or NumPy array in [y, x] order")
    parser.add_argument("--nx", type=int, default=60)
    parser.add_argument("--ny", type=int, default=20)
    parser.add_argument("--output", type=Path,
                        help="optional machine-readable JSON output")
    args = parser.parse_args()
    density = _read_density(args.density, args.nx, args.ny)
    result = solve_half_mbb_q2(density)
    result["density_source"] = str(args.density)
    rendered = json.dumps(result, indent=2, sort_keys=True)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(rendered + "\n", encoding="utf-8")
    print(rendered)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

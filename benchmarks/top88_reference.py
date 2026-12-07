"""Independent sparse reference for the DTU top88 density-filter MBB case.

This is a Python translation of the finite-element, density-filter, SIMP and
OC operations in the educational DTU top88.m code (ft=2). It is retained as a
numerical oracle, not used by the TO_D2 application. Source and setup:
https://www.topopt.mek.dtu.dk/apps-and-software/efficient-topology-optimization-in-matlab
"""

import argparse
import json

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


def _element_stiffness(poisson_ratio):
    a11 = np.array(
        [[12, 3, -6, -3], [3, 12, 3, 0], [-6, 3, 12, -3], [-3, 0, -3, 12]],
        dtype=float,
    )
    a12 = np.array(
        [[-6, -3, 0, 3], [-3, -6, -3, -6], [0, -3, -6, 3], [3, -6, 3, -6]],
        dtype=float,
    )
    b11 = np.array(
        [[-4, 3, -2, 9], [3, -4, -9, 4], [-2, -9, -4, -3], [9, 4, -3, -4]],
        dtype=float,
    )
    b12 = np.array(
        [[2, -3, 4, -9], [-3, 2, 9, -2], [4, 9, 2, 3], [-9, -2, 3, 2]],
        dtype=float,
    )
    a = np.block([[a11, a12], [a12.T, a11]])
    b = np.block([[b11, b12], [b12.T, b11]])
    return (a + poisson_ratio * b) / (24.0 * (1.0 - poisson_ratio**2))


def _density_filter(nx, ny, radius):
    rows = []
    columns = []
    weights = []
    reach = int(np.ceil(radius)) - 1
    for ix in range(nx):
        for iy in range(ny):
            row = ix * ny + iy
            for jx in range(max(0, ix - reach), min(nx, ix + reach + 1)):
                for jy in range(max(0, iy - reach), min(ny, iy + reach + 1)):
                    weight = radius - np.hypot(ix - jx, iy - jy)
                    if weight > 0.0:
                        rows.append(row)
                        columns.append(jx * ny + jy)
                        weights.append(weight)
    matrix = coo_matrix((weights, (rows, columns)), shape=(nx * ny, nx * ny)).tocsr()
    return matrix, np.asarray(matrix.sum(axis=1)).ravel()


def solve_mbb(
    nx,
    ny,
    volume_fraction,
    penalty,
    filter_radius,
    max_iterations=500,
    change_tolerance=0.01,
    poisson_ratio=0.3,
    minimum_stiffness_ratio=1e-9,
):
    """Solve the half-MBB problem using top88.m's density-filter branch."""
    if nx <= 0 or ny <= 0 or max_iterations <= 0:
        raise ValueError("mesh dimensions and iteration limit must be positive")
    ke = _element_stiffness(poisson_ratio)
    # MATLAB top88 numbers nodes with y varying fastest, then x.
    node_numbers = np.arange(1, (ny + 1) * (nx + 1) + 1).reshape(
        (ny + 1, nx + 1), order="F"
    )
    element_base = 2 * node_numbers[:-1, :-1] + 1
    offsets = np.array([0, 1, 2 * ny + 2, 2 * ny + 3, 2 * ny, 2 * ny + 1, -2, -1])
    dofs = (element_base.reshape(-1, order="F")[:, None] + offsets[None, :] - 1)

    number_of_dofs = 2 * (ny + 1) * (nx + 1)
    force = np.zeros(number_of_dofs)
    force[1] = -1.0
    fixed = np.unique(np.r_[np.arange(0, 2 * (ny + 1), 2), number_of_dofs - 1])
    free = np.setdiff1d(np.arange(number_of_dofs), fixed)
    row_indices = np.repeat(dofs, 8, axis=1).ravel()
    column_indices = np.tile(dofs, (1, 8)).ravel()

    filt, filter_sums = _density_filter(nx, ny, filter_radius)
    design = np.full(nx * ny, volume_fraction)
    physical_density = design.copy()
    element_energy = np.empty(nx * ny)
    change = 1.0
    compliance = float("nan")
    completed = 0

    while change > change_tolerance and completed < max_iterations:
        modulus = minimum_stiffness_ratio + physical_density**penalty * (
            1.0 - minimum_stiffness_ratio
        )
        values = (modulus[:, None] * ke.ravel()[None, :]).ravel()
        matrix = coo_matrix(
            (values, (row_indices, column_indices)),
            shape=(number_of_dofs, number_of_dofs),
        ).tocsr()
        matrix = (matrix + matrix.T) * 0.5
        displacement = np.zeros(number_of_dofs)
        displacement[free] = spsolve(matrix[free, :][:, free], force[free])
        local_displacement = displacement[dofs]
        element_energy[:] = np.sum((local_displacement @ ke) * local_displacement, axis=1)
        compliance = float(np.sum(modulus * element_energy))
        objective_gradient = (
            -penalty
            * (1.0 - minimum_stiffness_ratio)
            * physical_density ** (penalty - 1.0)
            * element_energy
        )
        objective_gradient = filt @ (objective_gradient / filter_sums)
        volume_gradient = filt @ (np.ones(nx * ny) / filter_sums)

        lower_multiplier = 0.0
        upper_multiplier = 1e9
        while (upper_multiplier - lower_multiplier) / (
            upper_multiplier + lower_multiplier
        ) > 1e-3:
            multiplier = 0.5 * (upper_multiplier + lower_multiplier)
            with np.errstate(invalid="ignore", divide="ignore"):
                ratio = np.sqrt(-objective_gradient / volume_gradient / multiplier)
            candidate = np.maximum(
                0.0,
                np.maximum(
                    design - 0.2,
                    np.minimum(1.0, np.minimum(design + 0.2, design * ratio)),
                ),
            )
            candidate_physical = (filt @ candidate) / filter_sums
            if candidate_physical.sum() > volume_fraction * nx * ny:
                lower_multiplier = multiplier
            else:
                upper_multiplier = multiplier

        change = float(np.max(np.abs(candidate - design)))
        design = candidate
        physical_density = candidate_physical
        completed += 1

    return {
        "iterations": completed,
        "compliance": compliance,
        "volume_fraction": float(physical_density.mean()),
        "change": change,
        "density": physical_density,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nx", type=int, default=60)
    parser.add_argument("--ny", type=int, default=20)
    parser.add_argument("--volume-fraction", type=float, default=0.5)
    parser.add_argument("--penalty", type=float, default=3.0)
    parser.add_argument("--filter-radius", type=float, default=1.5)
    parser.add_argument("--max-iterations", type=int, default=500)
    args = parser.parse_args()
    result = solve_mbb(
        args.nx,
        args.ny,
        args.volume_fraction,
        args.penalty,
        args.filter_radius,
        max_iterations=args.max_iterations,
    )
    result.pop("density")
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()

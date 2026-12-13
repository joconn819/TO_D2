#!/usr/bin/env python3
"""Independent CPU/SciPy Q2 elasticity reference for a 3D cantilever.

The density is piecewise constant per cell and comes from a structured TO_D2
VTU file. The script assembles tensor-product Q2 hexahedra independently of
deal.II/TO_D2 and solves with SciPy CG plus diagonal preconditioning.

Dependencies: NumPy and SciPy (see benchmarks/reference-requirements.txt).
Run with one BLAS/OpenMP thread and a 4 GiB process cap.
"""

from __future__ import annotations

import argparse
import gc
import hashlib
import json
import math
import os
from pathlib import Path
import sys

for _thread_variable in (
        "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
        "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_thread_variable] = "1"

import numpy as np  # noqa: E402
from scipy.sparse import coo_matrix  # noqa: E402
from scipy.sparse.linalg import LinearOperator, cg  # noqa: E402


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "realization"))
from density_grid_3d import read_vtu_density_3d  # noqa: E402


_GAUSS_1D = np.asarray([-math.sqrt(3.0 / 5.0), 0.0,
                         math.sqrt(3.0 / 5.0)], dtype=np.float64)
_GAUSS_WEIGHTS_1D = np.asarray([5.0 / 9.0, 8.0 / 9.0,
                                5.0 / 9.0], dtype=np.float64)
_LOCAL_NODES = np.asarray([
    (ix, iy, iz)
    for iz in range(3)
    for iy in range(3)
    for ix in range(3)
], dtype=np.int32)


def _shape_1d(xi: float) -> tuple[np.ndarray, np.ndarray]:
    """Q2 Lagrange values and derivatives at reference nodes (-1, 0, 1)."""
    values = np.asarray([
        0.5 * xi * (xi - 1.0),
        1.0 - xi * xi,
        0.5 * xi * (xi + 1.0),
    ], dtype=np.float64)
    derivatives = np.asarray([
        xi - 0.5,
        -2.0 * xi,
        xi + 0.5,
    ], dtype=np.float64)
    return values, derivatives


def _constitutive_matrix(young: float, poisson: float) -> np.ndarray:
    """3D isotropic elasticity matrix for engineering shear strains."""
    lam = young * poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson))
    mu = young / (2.0 * (1.0 + poisson))
    matrix = np.zeros((6, 6), dtype=np.float64)
    matrix[:3, :3] = lam
    np.fill_diagonal(matrix[:3, :3], lam + 2.0 * mu)
    matrix[3:, 3:] = np.eye(3, dtype=np.float64) * mu
    return matrix


def _element_stiffness(dx: float, dy: float, dz: float,
                       young: float, poisson: float) -> np.ndarray:
    """Integrate the 81×81 unit-density Q2 hexahedron matrix."""
    constitutive = _constitutive_matrix(young, poisson)
    stiffness = np.zeros((81, 81), dtype=np.float64)
    jacobian = dx * dy * dz / 8.0
    scale = (2.0 / dx, 2.0 / dy, 2.0 / dz)

    for qz, wz in zip(_GAUSS_1D, _GAUSS_WEIGHTS_1D):
        nz, dnz = _shape_1d(float(qz))
        for qy, wy in zip(_GAUSS_1D, _GAUSS_WEIGHTS_1D):
            ny, dny = _shape_1d(float(qy))
            for qx, wx in zip(_GAUSS_1D, _GAUSS_WEIGHTS_1D):
                nx, dnx = _shape_1d(float(qx))
                strain = np.zeros((6, 81), dtype=np.float64)
                for node, (ix, iy, iz) in enumerate(_LOCAL_NODES):
                    gx = dnx[ix] * ny[iy] * nz[iz] * scale[0]
                    gy = nx[ix] * dny[iy] * nz[iz] * scale[1]
                    gz = nx[ix] * ny[iy] * dnz[iz] * scale[2]
                    dof = 3 * node
                    strain[0, dof] = gx
                    strain[1, dof + 1] = gy
                    strain[2, dof + 2] = gz
                    strain[3, dof] = gy
                    strain[3, dof + 1] = gx
                    strain[4, dof + 1] = gz
                    strain[4, dof + 2] = gy
                    strain[5, dof] = gz
                    strain[5, dof + 2] = gx
                weight = jacobian * wx * wy * wz
                stiffness += (strain.T @ constitutive @ strain) * weight
    return stiffness


def _load_vector(case: dict, nx: int, ny: int, nz: int,
                 origin: tuple[float, float, float],
                 spacing: tuple[float, float, float]) -> tuple[np.ndarray, dict]:
    """Integrate the clipped Q2 traction patch over the x-maximum boundary."""
    mesh = case["mesh"]
    load = case["load"]
    patch = load["patch"]
    ox, oy, oz = origin
    dx, dy, dz = spacing
    y0 = oy + float(mesh["height"]) * (
        float(patch["center_y"]) - 0.5 * float(patch["width_y"]))
    y1 = oy + float(mesh["height"]) * (
        float(patch["center_y"]) + 0.5 * float(patch["width_y"]))
    z0 = oz + float(mesh["depth"]) * (
        float(patch["center_z"]) - 0.5 * float(patch["width_z"]))
    z1 = oz + float(mesh["depth"]) * (
        float(patch["center_z"]) + 0.5 * float(patch["width_z"]))
    traction = float(load["vertical_traction"])
    expected_area = (y1 - y0) * (z1 - z0)
    number_of_nodes = (2 * nx + 1) * (2 * ny + 1) * (2 * nz + 1)
    rhs = np.zeros(3 * number_of_nodes, dtype=np.float64)
    integrated_area = 0.0

    for k in range(nz):
        cell_z0, cell_z1 = oz + k * dz, oz + (k + 1) * dz
        clipped_z0, clipped_z1 = max(cell_z0, z0), min(cell_z1, z1)
        if clipped_z1 <= clipped_z0:
            continue
        for j in range(ny):
            cell_y0, cell_y1 = oy + j * dy, oy + (j + 1) * dy
            clipped_y0, clipped_y1 = max(cell_y0, y0), min(cell_y1, y1)
            if clipped_y1 <= clipped_y0:
                continue
            face_area = (clipped_y1 - clipped_y0) * (clipped_z1 - clipped_z0)
            integrated_area += face_area
            for qy, wy in zip(_GAUSS_1D, _GAUSS_WEIGHTS_1D):
                y = clipped_y0 + 0.5 * (float(qy) + 1.0) * (clipped_y1 - clipped_y0)
                eta = 2.0 * (y - cell_y0) / dy - 1.0
                shape_y, _ = _shape_1d(eta)
                for qz, wz in zip(_GAUSS_1D, _GAUSS_WEIGHTS_1D):
                    z = clipped_z0 + 0.5 * (float(qz) + 1.0) * (clipped_z1 - clipped_z0)
                    zeta = 2.0 * (z - cell_z0) / dz - 1.0
                    shape_z, _ = _shape_1d(zeta)
                    weight = 0.25 * face_area * wy * wz
                    for iz in range(3):
                        for iy in range(3):
                            if shape_y[iy] == 0.0 or shape_z[iz] == 0.0:
                                continue
                            i_node, j_node, k_node = 2 * nx, 2 * j + iy, 2 * k + iz
                            node_id = ((k_node * (2 * ny + 1) + j_node)
                                       * (2 * nx + 1) + i_node)
                            rhs[3 * node_id + 1] += (
                                traction * shape_y[iy] * shape_z[iz] * weight)

    expected_force = traction * expected_area
    applied_force = float(rhs.reshape(-1, 3)[:, 1].sum())
    force_scale = max(1.0, abs(expected_force))
    if not math.isclose(integrated_area, expected_area, rel_tol=1e-12, abs_tol=1e-12):
        raise ValueError(
            f"clipped Q2 load area {integrated_area:.16g} != "
            f"requested {expected_area:.16g}")
    if abs(applied_force - expected_force) > 2e-12 * force_scale:
        raise ValueError(
            f"Q2 traction resultant {applied_force:.16g} != "
            f"requested {expected_force:.16g}")
    if not math.isfinite(integrated_area) or integrated_area <= 0.0:
        raise ValueError(f"invalid clipped traction area {integrated_area}")
    return rhs, {
        "patch_area": integrated_area,
        "expected_vertical_force": expected_force,
        "applied_vertical_force": applied_force,
    }


def _verify_case(case: dict, grid) -> tuple[int, int, int]:
    if (case.get("physics") != "elasticity" or case.get("dimension") != 3 or
            case.get("benchmark") != "cantilever"):
        raise ValueError("reference accepts 3D cantilever elasticity only")
    mesh = case.get("mesh", {})
    if mesh.get("type") != "generated_box":
        raise ValueError("reference requires a generated structured box")
    nx, ny, nz = (int(mesh[key]) for key in ("nx", "ny", "nz"))
    if min(nx, ny, nz) <= 0 or (grid.nx, grid.ny, grid.nz) != (nx, ny, nz):
        raise ValueError(
            "density VTU dimensions do not match the case mesh: "
            f"VTU={(grid.nx, grid.ny, grid.nz)} case={(nx, ny, nz)}")

    origin = tuple(float(value) for value in mesh.get("origin", (0.0, 0.0, 0.0)))
    extents = tuple(float(mesh[key]) for key in ("width", "height", "depth"))
    if any(not math.isfinite(value) or value <= 0.0 for value in extents):
        raise ValueError("generated box extents must be finite and positive")
    spacing = tuple(float(mesh[key]) / int(mesh[count]) for key, count in (
        ("width", "nx"), ("height", "ny"), ("depth", "nz")))
    tolerance = 1e-10 * max(1.0, *(abs(v) for v in (*origin, *spacing)))
    if (any(abs(a - b) > tolerance for a, b in zip(grid.origin, origin)) or
            any(abs(a - b) > tolerance for a, b in zip(grid.spacing, spacing))):
        raise ValueError("density VTU physical coordinates do not match the case")

    realization = case.get("realization", {})
    attachments = realization.get("attachments", [])
    supports = [item for item in attachments if item.get("kind") == "support"]
    if not supports or any(item.get("face") != "x_min" for item in supports):
        raise ValueError("reference supports the clamp on x_min only")
    load = case.get("load", {})
    if "patch" not in load or "vertical_traction" not in load:
        raise ValueError("case requires a vertical traction patch")
    patch = load["patch"]
    load_attachments = [item for item in attachments if item.get("kind") == "load"]
    if load_attachments and any(item.get("face") != "x_max" for item in load_attachments):
        raise ValueError("reference supports its traction patch on x_max only")
    for key in ("center_y", "center_z", "width_y", "width_z"):
        value = float(patch[key])
        if not math.isfinite(value):
            raise ValueError(f"load.patch.{key} must be finite")
    if (float(patch["width_y"]) <= 0.0 or float(patch["width_z"]) <= 0.0 or
            not math.isfinite(float(load["vertical_traction"]))):
        raise ValueError("traction and patch widths must be finite and positive")
    for center_key, width_key in (("center_y", "width_y"),
                                  ("center_z", "width_z")):
        center, patch_width = float(patch[center_key]), float(patch[width_key])
        if center - 0.5 * patch_width < 0.0 or center + 0.5 * patch_width > 1.0:
            raise ValueError("load patch must lie within the normalized x_max face")
    return nx, ny, nz


def _verify_application_case(source: dict, application: dict,
                             dimensions: tuple[int, int, int]) -> None:
    if (application.get("physics") != "elasticity" or
            application.get("dimension") != 3 or
            application.get("benchmark") != "cantilever" or
            application.get("mesh", {}).get("type") != "generated_box" or
            application.get("discretization", {}).get("polynomial_degree") != 2):
        raise ValueError("application case must use 3D Q2 cantilever elasticity")
    source_mesh, app_mesh = source["mesh"], application["mesh"]
    if tuple(int(app_mesh[key]) for key in ("nx", "ny", "nz")) != dimensions:
        raise ValueError("application Q2 case mesh dimensions do not match the field")
    for key in ("width", "height", "depth"):
        if not math.isclose(float(source_mesh[key]), float(app_mesh[key]),
                            rel_tol=1e-12, abs_tol=1e-12):
            raise ValueError(f"application Q2 mesh {key} differs from source case")
    source_origin = tuple(source_mesh.get("origin", (0.0, 0.0, 0.0)))
    app_origin = tuple(app_mesh.get("origin", (0.0, 0.0, 0.0)))
    if source_origin != app_origin:
        raise ValueError("application Q2 mesh origin differs from source case")
    for section, keys in (("material", ("young_modulus", "poisson_ratio")),
                          ("load", ("vertical_traction",))):
        for key in keys:
            if not math.isclose(float(source[section][key]),
                                float(application[section][key]),
                                rel_tol=1e-12, abs_tol=1e-12):
                raise ValueError(f"application Q2 {section}.{key} differs")
    for key in ("center_y", "center_z", "width_y", "width_z"):
        if not math.isclose(float(source["load"]["patch"][key]),
                            float(application["load"]["patch"][key]),
                            rel_tol=1e-12, abs_tol=1e-12):
            raise ValueError(f"application Q2 load.patch.{key} differs")
    source_opt = source.get("optimization", {})
    app_opt = application.get("optimization", {})
    for key, default in (("penalty", 3.0), ("minimum_stiffness_ratio", 1e-3)):
        if not math.isclose(float(source_opt.get(key, default)),
                            float(app_opt.get(key, default)),
                            rel_tol=1e-12, abs_tol=1e-12):
            raise ValueError(f"application Q2 optimization.{key} differs")
    for case in (source, application):
        if case.get("optimization", {}).get("material_interpolation", "SIMP") != "SIMP":
            raise ValueError("independent reference currently supports SIMP only")


def solve(case: dict, density: np.ndarray, *, cg_tolerance: float = 1e-10,
          maximum_iterations: int = 5000,
          maximum_triplet_mib: float = 1024.0) -> dict:
    """Solve one Q2 state, reporting true residual and equilibrium balance."""
    mesh, material, optimization = (case["mesh"], case["material"],
                                    case["optimization"])
    nx, ny, nz = (int(mesh[key]) for key in ("nx", "ny", "nz"))
    if density.shape != (nz, ny, nx):
        raise ValueError(
            f"density shape {density.shape} does not match case {(nz, ny, nx)}")
    if (not np.all(np.isfinite(density)) or np.any(density < 0.0) or
            np.any(density > 1.0)):
        raise ValueError("density values must be finite and in [0, 1]")
    if (not math.isfinite(cg_tolerance) or cg_tolerance <= 0.0 or
            maximum_iterations <= 0):
        raise ValueError("CG tolerance and maximum iterations must be positive")

    width, height, depth = (float(mesh[key]) for key in ("width", "height", "depth"))
    origin = tuple(float(v) for v in mesh.get("origin", (0.0, 0.0, 0.0)))
    dx, dy, dz = width / nx, height / ny, depth / nz
    young = float(material["young_modulus"])
    poisson = float(material["poisson_ratio"])
    floor = float(optimization.get("minimum_stiffness_ratio", 1e-3))
    penalty = float(optimization.get("penalty", 3.0))
    if (not math.isfinite(young) or young <= 0.0 or
            not math.isfinite(poisson) or not -1.0 < poisson < 0.5 or
            not math.isfinite(floor) or not 0.0 <= floor <= 1.0 or
            not math.isfinite(penalty) or penalty <= 0.0):
        raise ValueError("invalid elasticity material or SIMP settings")

    n_cells = nx * ny * nz
    n_local_dofs = 81
    raw_triplets = n_cells * n_local_dofs * n_local_dofs
    triplet_mib = raw_triplets * (2 * np.dtype(np.int32).itemsize +
                                  np.dtype(np.float64).itemsize) / (1024.0 ** 2)
    if triplet_mib > maximum_triplet_mib:
        raise MemoryError(
            f"Q2 assembly needs about {triplet_mib:.1f} MiB for raw triplets, "
            f"above the configured {maximum_triplet_mib:.1f} MiB cap")

    local_stiffness = _element_stiffness(dx, dy, dz, young, poisson)
    effective_modulus = floor + (1.0 - floor) * density.ravel(order="C") ** penalty

    # Q2 nodes occupy offsets 0, 1, and 2 within each element; multiplying
    # these by two would address nodes beyond the (2*n+1) global grid.
    local_offsets = _LOCAL_NODES
    kk, jj, ii = np.indices((nz, ny, nx), dtype=np.int32)
    cell_nodes = np.empty((n_cells, 27), dtype=np.int32)
    for local_node, (ox, oy, oz) in enumerate(local_offsets):
        cell_nodes[:, local_node] = (
            ((2 * kk.ravel() + oz) * (2 * ny + 1) +
             (2 * jj.ravel() + oy)) * (2 * nx + 1) +
            (2 * ii.ravel() + ox))
    del kk, jj, ii
    element_dofs = (
        3 * cell_nodes[:, :, None] + np.arange(3, dtype=np.int32)
    ).reshape(n_cells, n_local_dofs)
    del cell_nodes

    rows = np.repeat(element_dofs, n_local_dofs, axis=1).ravel()
    columns = np.tile(element_dofs, (1, n_local_dofs)).ravel()
    values = (effective_modulus[:, None, None] *
              local_stiffness[None, :, :]).ravel()
    number_of_nodes = (2 * nx + 1) * (2 * ny + 1) * (2 * nz + 1)
    number_of_dofs = 3 * number_of_nodes
    if number_of_dofs >= np.iinfo(np.int32).max:
        raise ValueError("Q2 reference exceeds 32-bit sparse index capacity")
    matrix = coo_matrix(
        (values, (rows, columns)), shape=(number_of_dofs, number_of_dofs)
    ).tocsr()
    del rows, columns, values, element_dofs, effective_modulus, local_stiffness
    gc.collect()

    rhs, load_metrics = _load_vector(case, nx, ny, nz, origin, (dx, dy, dz))
    n_nodes_x, n_nodes_y, n_nodes_z = 2 * nx + 1, 2 * ny + 1, 2 * nz + 1
    coordinates_grid = np.indices((n_nodes_z, n_nodes_y, n_nodes_x), dtype=np.float64)
    coordinates = np.column_stack((
        origin[0] + dx * coordinates_grid[2].ravel(),
        origin[1] + dy * coordinates_grid[1].ravel(),
        origin[2] + dz * coordinates_grid[0].ravel(),
    ))
    del coordinates_grid
    clamp_nodes = np.arange(n_nodes_z, dtype=np.int32)[:, None] * n_nodes_y
    clamp_nodes = (clamp_nodes + np.arange(n_nodes_y, dtype=np.int32)[None, :]).ravel()
    clamp_nodes *= n_nodes_x
    fixed = (3 * clamp_nodes[:, None] + np.arange(3, dtype=np.int32)).ravel()
    free_mask = np.ones(number_of_dofs, dtype=bool)
    free_mask[fixed] = False
    free = np.flatnonzero(free_mask)
    reduced = matrix[free][:, free].tocsr()
    diagonal = reduced.diagonal()
    if np.any(diagonal <= 0.0) or not np.all(np.isfinite(diagonal)):
        raise ValueError("assembled free Q2 stiffness has an invalid diagonal")
    preconditioner = LinearOperator(
        reduced.shape, matvec=lambda vector: vector / diagonal, dtype=np.float64)
    iterations = 0

    def count_iteration(_vector):
        nonlocal iterations
        iterations += 1

    displacement = np.zeros(number_of_dofs, dtype=np.float64)
    displacement[free], info = cg(
        reduced, rhs[free], rtol=cg_tolerance, atol=0.0,
        maxiter=maximum_iterations, M=preconditioner,
        callback=count_iteration,
    )
    if info != 0:
        raise RuntimeError(f"independent Q2 CG did not converge (info={info})")
    residual = matrix @ displacement - rhs
    relative_free_residual = float(
        np.linalg.norm(residual[free]) /
        max(np.linalg.norm(rhs[free]), np.finfo(np.float64).tiny))
    reaction = np.zeros_like(rhs)
    reaction[fixed] = residual[fixed]
    nodal_force = rhs.reshape(-1, 3)
    nodal_reaction = reaction.reshape(-1, 3)
    applied_force = nodal_force.sum(axis=0)
    support_reaction = nodal_reaction.sum(axis=0)
    applied_moment = np.cross(coordinates, nodal_force).sum(axis=0)
    support_moment = np.cross(coordinates, nodal_reaction).sum(axis=0)
    relative_force_imbalance = float(
        np.linalg.norm(applied_force + support_reaction) /
        max(1.0, np.linalg.norm(applied_force)))
    relative_moment_imbalance = float(
        np.linalg.norm(applied_moment + support_moment) /
        max(1.0, np.linalg.norm(applied_moment)))
    return {
        "reference": "independent_numpy_scipy_q2_3d_elasticity",
        "q2_cells": [nx, ny, nz],
        "global_dofs": number_of_dofs,
        "free_dofs": int(free.size),
        "compliance": float(rhs @ displacement),
        "cg_iterations": iterations,
        "cg_requested_relative_tolerance": cg_tolerance,
        "relative_free_residual": relative_free_residual,
        "applied_force_xyz": applied_force.tolist(),
        "support_reaction_xyz": support_reaction.tolist(),
        "relative_force_imbalance": relative_force_imbalance,
        "applied_moment_xyz": applied_moment.tolist(),
        "support_reaction_moment_xyz": support_moment.tolist(),
        "relative_moment_imbalance": relative_moment_imbalance,
        "equilibrium_checks": {
            "free_residual_tolerance": 1e-9,
            "free_residual_status": "pass" if relative_free_residual <= 1e-9 else "fail",
            "force_imbalance_tolerance": 1e-8,
            "force_imbalance_status": "pass" if relative_force_imbalance <= 1e-8 else "fail",
            "moment_imbalance_tolerance": 1e-8,
            "moment_imbalance_status": "pass" if relative_moment_imbalance <= 1e-8 else "fail",
        },
        "raw_assembly_triplet_mib": triplet_mib,
        **load_metrics,
    }


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_case", type=Path,
                        help="frozen physical settings from the optimized Q1 case")
    parser.add_argument("source_density_vtu", type=Path,
                        help="archived piecewise-constant optimized cell-density VTU")
    parser.add_argument("--cg-tolerance", type=float, default=1e-10)
    parser.add_argument("--maximum-iterations", type=int, default=5000)
    parser.add_argument("--maximum-triplet-mib", type=float, default=1024.0)
    parser.add_argument("--target-q2-case", type=Path, required=True,
                        help="Q2 mesh/material/load case receiving the coarse field")
    parser.add_argument("--application-summary", type=Path,
                        help="TO_D2 optimization.json; compares initial_compliance")
    parser.add_argument("--initial-design-output", type=Path,
                        help="write the volume-preserving coarse Q2 initial-design JSON")
    parser.add_argument("--application-tolerance", type=float, default=2e-6)
    parser.add_argument("--output", type=Path,
                        help="optional machine-readable JSON output")
    args = parser.parse_args(argv)
    if (args.maximum_iterations <= 0 or not math.isfinite(args.cg_tolerance) or
            args.cg_tolerance <= 0.0 or
            not math.isfinite(args.maximum_triplet_mib) or
            args.maximum_triplet_mib <= 0.0):
        parser.error("CG limits and triplet memory budget must be positive")
    case = json.loads(args.source_case.read_text(encoding="utf-8"))
    grid = read_vtu_density_3d(args.source_density_vtu)
    try:
        dimensions = _verify_case(case, grid)
        fine_density = np.asarray(grid.density, dtype=np.float64)
        if any(value % 2 for value in dimensions):
            raise ValueError("conservative 2x2x2 coarsening requires even source dimensions")
        nx, ny, nz = dimensions
        density = fine_density.reshape(nz // 2, 2, ny // 2, 2, nx // 2, 2).mean(
            axis=(1, 3, 5))
        if not math.isclose(float(density.mean()), float(fine_density.mean()),
                            rel_tol=0.0, abs_tol=2e-15):
            raise ValueError("2x2x2 density coarsening did not preserve mean volume")
        app_case = json.loads(args.target_q2_case.read_text(encoding="utf-8"))
        coarse_dimensions = (nx // 2, ny // 2, nz // 2)
        _verify_application_case(case, app_case, coarse_dimensions)
        from tools.case_config import load_case, structured_design_domain_identity
        resolved_target = load_case(args.target_q2_case)
        identity, design_count, order = structured_design_domain_identity(
            resolved_target, args.target_q2_case)
        values = density.ravel(order="C").tolist()
        if len(values) != design_count:
            raise ValueError(
                f"coarse field has {len(values)} values, expected {design_count}")
        document = {
            "schema_version": 1,
            "dimension": 3,
            "effective_subdivisions": resolved_target["mesh"][
                "effective_subdivisions"][:3],
            "design_order": order,
            "design_domain_identity": identity,
            "values": values,
        }
        design_path = (args.target_q2_case.resolve().parent /
                       resolved_target["optimization"]["initial_design_file"])
        recorded_design = json.loads(design_path.read_text(encoding="utf-8"))
        if recorded_design != document:
            raise ValueError(
                "target Q2 case initial_design_file is not the exact 2x2x2 volume-averaged source field")
        if args.initial_design_output:
            args.initial_design_output.parent.mkdir(parents=True, exist_ok=True)
            args.initial_design_output.write_text(
                json.dumps(document, indent=2) + "\n", encoding="utf-8")
        result = solve(
            app_case, density,
            cg_tolerance=args.cg_tolerance,
            maximum_iterations=args.maximum_iterations,
            maximum_triplet_mib=args.maximum_triplet_mib,
        )
    except (KeyError, TypeError, ValueError, MemoryError, RuntimeError) as error:
        parser.error(str(error))

    result.update({
        "source_case": case.get("name", str(args.source_case)),
        "source_case_path": str(args.source_case),
        "density_field_path": str(args.source_density_vtu),
        "density_field_sha256": _sha256(args.source_density_vtu),
        "coarse_density_sha256": hashlib.sha256(
            np.asarray(density, dtype="<f8").tobytes(order="C")).hexdigest(),
        "target_q2_initial_design_sha256": _sha256(design_path),
        "target_q2_case": app_case.get("name", str(args.target_q2_case)),
        "source_density_mean": float(fine_density.mean()),
        "coarse_density_mean": float(density.mean()),
        "source_density_dimensions_xyz": list(dimensions),
        "q2_density_dimensions_xyz": [dimensions[0] // 2, dimensions[1] // 2,
                                       dimensions[2] // 2],
        "coarsening": "mean of each aligned 2x2x2 Q1 cell block; preserves global volume",
        "density_grid_origin_xyz": list(grid.origin),
        "density_grid_spacing_xyz": list(grid.spacing),
        "thread_limit": 1,
    })
    if args.application_summary:
        app_summary = json.loads(args.application_summary.read_text(encoding="utf-8"))
        # The runner's optimization summary uses initial_objective; some
        # standalone references expose initial_compliance. This target case
        # is validated as a compliance objective above.
        app_response = app_summary.get(
            "initial_compliance", app_summary.get("initial_objective"))
        if app_response is None:
            parser.error("application summary has no initial compliance/objective")
        app_compliance = float(app_response)
        if (not math.isfinite(app_compliance) or app_compliance <= 0.0 or
                not math.isfinite(args.application_tolerance) or
                args.application_tolerance <= 0.0):
            parser.error("application response must be finite and tolerance positive")
        relative_error = abs(result["compliance"] - app_compliance) / max(
            abs(app_compliance), np.finfo(np.float64).tiny)
        result["application_comparison"] = {
            "case": app_case.get("name", str(args.target_q2_case)),
            "compliance": app_compliance,
            "relative_error": relative_error,
            "tolerance": args.application_tolerance,
            "status": "pass" if relative_error <= args.application_tolerance else "fail",
        }
        result["application_comparison"]["initial_design_file"] = app_case["optimization"]["initial_design_file"]
    else:
        result["application_comparison"] = {
            "status": "pending; supply --application-summary after the fixed-density Q2 application solve"
        }

    rendered = json.dumps(result, indent=2, sort_keys=True)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(rendered + "\n", encoding="utf-8")
    print(rendered)
    equilibrium_statuses = result["equilibrium_checks"]
    if (any(key.endswith("_status") and value != "pass"
            for key, value in equilibrium_statuses.items()) or
            (args.application_summary and
             result["application_comparison"]["status"] != "pass")):
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

#!/usr/bin/env python3
"""Independent sparse Q1 reference for the 3D structured cantilever.

Requires NumPy and SciPy from ``benchmarks/reference-requirements.txt``.
Supports the generated 2.0×1.0×1.0 cantilever on regular Q1 hexahedral grids.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import LinearOperator, cg
from scipy.interpolate import RegularGridInterpolator

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from density_grid_3d import read_vtu_density_3d  # noqa: E402


_CORNERS = np.asarray([
    [0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0],
    [0, 0, 1], [1, 0, 1], [0, 1, 1], [1, 1, 1],
], dtype=np.int64)


def _element_stiffness(dx: float, dy: float, dz: float,
                       poisson_ratio: float) -> np.ndarray:
    """Return the 24×24 unit-Young's-modulus Q1 hexahedron matrix."""
    young = 1.0
    nu = float(poisson_ratio)
    lam = young * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
    mu = young / (2.0 * (1.0 + nu))
    constitutive = np.zeros((6, 6), dtype=np.float64)
    constitutive[:3, :3] = lam
    np.fill_diagonal(constitutive[:3, :3], lam + 2.0 * mu)
    constitutive[3:, 3:] = np.eye(3) * mu

    gauss = 0.5 * (1.0 + np.asarray([-1.0, 1.0]) / math.sqrt(3.0))
    weights = (0.5, 0.5)
    matrix = np.zeros((24, 24), dtype=np.float64)
    jacobian = dx * dy * dz
    for ix, xi in enumerate(gauss):
        for iy, eta in enumerate(gauss):
            for iz, zeta in enumerate(gauss):
                point = (xi, eta, zeta)
                gradients = np.empty((8, 3), dtype=np.float64)
                for node, corner in enumerate(_CORNERS):
                    factors = [point[a] if corner[a] else 1.0 - point[a]
                               for a in range(3)]
                    for axis in range(3):
                        derivative = 1.0 if corner[axis] else -1.0
                        for other in range(3):
                            if other != axis:
                                derivative *= factors[other]
                        gradients[node, axis] = derivative / (dx, dy, dz)[axis]
                strain = np.zeros((6, 24), dtype=np.float64)
                for node, (gx, gy, gz) in enumerate(gradients):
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
                weight = jacobian * weights[ix] * weights[iy] * weights[iz]
                matrix += strain.T @ constitutive @ strain * weight
    return matrix


def _load_vector(case: dict, nx: int, ny: int, nz: int,
                 origin: tuple[float, float, float],
                 spacing: tuple[float, float, float]) -> tuple[np.ndarray, dict]:
    """Integrate the exact clipped 20% traction patch on the x-max face."""
    mesh = case["mesh"]
    load = case["load"]
    patch = load["patch"]
    ox, oy, oz = origin
    dx, dy, dz = spacing
    height, depth = float(mesh["height"]), float(mesh["depth"])
    y0 = oy + height * (float(patch["center_y"]) - 0.5 * float(patch["width_y"]))
    y1 = oy + height * (float(patch["center_y"]) + 0.5 * float(patch["width_y"]))
    z0 = oz + depth * (float(patch["center_z"]) - 0.5 * float(patch["width_z"]))
    z1 = oz + depth * (float(patch["center_z"]) + 0.5 * float(patch["width_z"]))
    traction = np.asarray(load.get("traction_vector",
                                   [0., load.get("vertical_traction", 0.), 0.]), dtype=float)
    if traction.shape != (3,) or not np.all(np.isfinite(traction)):
        raise ValueError("invalid traction vector")
    expected_area = (y1 - y0) * (z1 - z0)
    rhs = np.zeros(3 * (nx + 1) * (ny + 1) * (nz + 1), dtype=np.float64)
    integrated_area = 0.0
    gauss = 0.5 * (1.0 + np.asarray([-1.0, 1.0]) / math.sqrt(3.0))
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
            for gy in gauss:
                y = clipped_y0 + gy * (clipped_y1 - clipped_y0)
                eta = (y - cell_y0) / dy
                for gz in gauss:
                    z = clipped_z0 + gz * (clipped_z1 - clipped_z0)
                    zeta = (z - cell_z0) / dz
                    weight = face_area / 4.0
                    for node, corner in enumerate(_CORNERS):
                        if corner[0] != 1:
                            continue
                        ny_shape = eta if corner[1] else 1.0 - eta
                        nz_shape = zeta if corner[2] else 1.0 - zeta
                        i, jj, kk = nx, j + int(corner[1]), k + int(corner[2])
                        node_id = (kk * (ny + 1) + jj) * (nx + 1) + i
                        rhs[3 * node_id:3 * node_id + 3] += traction * ny_shape * nz_shape * weight
    if not math.isclose(integrated_area, expected_area, rel_tol=1e-12, abs_tol=1e-12):
        raise ValueError(
            f"clipped load area {integrated_area:.16g} != requested {expected_area:.16g}"
        )
    expected_vector = traction * expected_area
    applied_vector = np.sum(rhs.reshape(-1, 3), axis=0)
    if not np.allclose(applied_vector, expected_vector, rtol=1e-12, atol=1e-12):
        raise ValueError(f"load resultant {applied_vector} != expected {expected_vector}")
    expected_force = float(expected_vector[1])
    applied_force = float(applied_vector[1])
    if "body_force" in load:
        grid = load["body_force"]
        lower, upper = np.asarray(grid["lower"]), np.asarray(grid["upper"])
        axes = [np.linspace(lower[a], upper[a], grid["n"+axis])
                for a, axis in enumerate(("x", "y", "z"))]
        force = RegularGridInterpolator(
            (axes[2], axes[1], axes[0]),
            np.asarray(grid["values"]).reshape(grid["nz"], grid["ny"], grid["nx"], 3),
            bounds_error=True)
        for k in range(nz):
            for j in range(ny):
                for i in range(nx):
                    for gx in gauss:
                        for gy in gauss:
                            for gz in gauss:
                                point = np.asarray(origin) + np.array(
                                    [(i+gx)*dx, (j+gy)*dy, (k+gz)*dz])
                                value = force((point[2], point[1], point[0]))
                                for corner in _CORNERS:
                                    shape = np.prod([g if c else 1-g for g, c in
                                                     zip((gx, gy, gz), corner)])
                                    ii, jj, kk = np.array([i, j, k]) + corner
                                    node = (kk*(ny+1)+jj)*(nx+1)+ii
                                    rhs[3*node:3*node+3] += value*shape*dx*dy*dz/8
    return rhs, {
        "patch_area": integrated_area,
        "expected_vertical_force": expected_force,
        "applied_vertical_force": applied_force,
    }


def solve(case: dict, density: np.ndarray, relative_tolerance: float = 1e-10,
          maximum_iterations: int = 3000, material_scales=None, solid_mask=None,
          material_poisson=None, point=None, return_gradient=False) -> dict:
    """Solve one 3D Q1 NAND state with independent sparse assembly and CG."""
    mesh = case["mesh"]
    nx, ny, nz = int(mesh["nx"]), int(mesh["ny"]), int(mesh["nz"])
    width, height, depth = (float(mesh[key]) for key in ("width", "height", "depth"))
    origin = tuple(float(v) for v in mesh.get("origin", (0.0, 0.0, 0.0)))
    spacing = (width / nx, height / ny, depth / nz)
    dx, dy, dz = spacing
    if density.shape != (nz, ny, nx):
        raise ValueError(f"density field shape {density.shape} does not match {(nz, ny, nx)}")
    if not np.all(np.isfinite(density)) or np.any(density < 0.0) or np.any(density > 1.0):
        raise ValueError("density values must be finite and in [0, 1]")

    material = case["material"]
    young = float(material["young_modulus"])
    poisson = float(material["poisson_ratio"])
    optimization = case["optimization"]
    floor = float(optimization.get("minimum_stiffness_ratio", 1e-3))
    penalty = float(optimization.get("penalty", 3.0))
    if not math.isfinite(young) or young <= 0.0:
        raise ValueError("Young's modulus must be finite and positive")
    if not math.isfinite(poisson) or not -1.0 < poisson < 0.5:
        raise ValueError("Poisson ratio must be finite and in (-1, 0.5)")
    if not math.isfinite(floor) or not 0.0 <= floor <= 1.0:
        raise ValueError("minimum stiffness ratio must be finite and in [0, 1]")
    if not math.isfinite(penalty) or penalty <= 0.0:
        raise ValueError("SIMP penalty must be finite and positive")
    if (not math.isfinite(relative_tolerance) or relative_tolerance <= 0.0 or
            maximum_iterations <= 0):
        raise ValueError("CG tolerance and maximum iterations must be positive")
    element = _element_stiffness(dx, dy, dz, poisson)
    modulus = young * (floor + (1.0 - floor) * density.ravel() ** penalty)
    if material_scales is not None:
        if material_scales.shape != density.shape or not np.all(np.isfinite(material_scales)) or np.any(material_scales <= 0):
            raise ValueError("material scales must be positive and match density shape")
        modulus *= material_scales.ravel()
    if solid_mask is not None:
        if solid_mask.shape != density.shape or solid_mask.dtype != np.bool_:
            raise ValueError("solid mask must be boolean and match density shape")
        modulus *= solid_mask.ravel()
    if material_poisson is not None and (
            material_poisson.shape != density.shape or not np.all(np.isfinite(material_poisson)) or
            np.any(material_poisson <= -1) or np.any(material_poisson >= .5)):
        raise ValueError("invalid regional Poisson ratios")

    kk, jj, ii = np.indices((nz, ny, nx), dtype=np.int64)
    cell_origins = np.stack((ii.ravel(), jj.ravel(), kk.ravel()), axis=1)
    cell_nodes = cell_origins[:, None, :] + _CORNERS[None, :, :]
    node_ids = ((cell_nodes[:, :, 2] * (ny + 1) + cell_nodes[:, :, 1])
                * (nx + 1) + cell_nodes[:, :, 0])
    dofs = (3 * node_ids[:, :, None] + np.arange(3, dtype=np.int64)).reshape(-1, 24)
    rows = np.repeat(dofs, 24, axis=1).ravel()
    columns = np.tile(dofs, (1, 24)).ravel()
    if material_poisson is None:
        values = (modulus[:, None, None] * element[None, :, :]).ravel()
    else:
        values = np.empty((len(modulus), 24, 24))
        for nu in np.unique(material_poisson):
            indices = np.flatnonzero(material_poisson.ravel() == nu)
            values[indices] = modulus[indices, None, None] * _element_stiffness(
                dx, dy, dz, float(nu))
        values = values.ravel()
    size = 3 * (nx + 1) * (ny + 1) * (nz + 1)
    matrix = coo_matrix((values, (rows, columns)), shape=(size, size)).tocsr()
    matrix.sum_duplicates()
    del rows, columns, values, dofs, node_ids, cell_nodes, cell_origins, ii, jj, kk

    rhs, load_metrics = _load_vector(case, nx, ny, nz, origin, spacing)
    coordinates = np.asarray([
        (origin[0] + i * dx, origin[1] + j * dy, origin[2] + k * dz)
        for k in range(nz + 1)
        for j in range(ny + 1)
        for i in range(nx + 1)
    ], dtype=np.float64)
    node_ids_clamped = np.arange((ny + 1) * (nz + 1), dtype=np.int64) * (nx + 1)
    fixed = (3 * node_ids_clamped[:, None] + np.arange(3)[None, :]).ravel()
    free_mask = matrix.diagonal() > 0
    if np.any((matrix.diagonal() <= 0) & (rhs != 0)):
        raise ValueError("load acts on a node outside the solid")
    free_mask[fixed] = False
    free = np.flatnonzero(free_mask)
    reduced = matrix[free][:, free].tocsr()
    diagonal = reduced.diagonal()
    if np.any(diagonal <= 0.0) or not np.all(np.isfinite(diagonal)):
        raise ValueError("assembled free stiffness has an invalid diagonal")
    preconditioner = LinearOperator(reduced.shape, matvec=lambda x: x / diagonal, dtype=np.float64)
    iterations = 0

    def count_iteration(_):
        nonlocal iterations
        iterations += 1

    solution = np.zeros(size, dtype=np.float64)
    solution[free], info = cg(
        reduced, rhs[free], rtol=relative_tolerance, atol=0.0,
        maxiter=maximum_iterations, M=preconditioner, callback=count_iteration,
    )
    if info != 0:
        raise RuntimeError(f"reference CG did not converge; scipy_cg_info={info}")
    residual = matrix @ solution - rhs
    relative_free_residual = float(
        np.linalg.norm(residual[free]) / max(np.linalg.norm(rhs[free]), np.finfo(float).tiny)
    )
    reaction = np.zeros(size, dtype=np.float64)
    reaction[fixed] = residual[fixed]
    nodal_rhs = rhs.reshape(-1, 3)
    nodal_reaction = reaction.reshape(-1, 3)
    applied_force = np.sum(nodal_rhs, axis=0)
    support_reaction = np.sum(nodal_reaction, axis=0)
    applied_moment = np.sum(np.cross(coordinates, nodal_rhs), axis=0)
    support_moment = np.sum(np.cross(coordinates, nodal_reaction), axis=0)
    force_imbalance = float(
        np.linalg.norm(applied_force + support_reaction)
        / max(1.0, np.linalg.norm(applied_force))
    )
    moment_imbalance = float(
        np.linalg.norm(applied_moment + support_moment)
        / max(1.0, np.linalg.norm(applied_moment))
    )
    point_result = {}
    if point is not None:
        normalized = np.asarray([point[axis] for axis in ("x", "y", "z")], dtype=float)
        if not np.all(np.isfinite(normalized)) or np.any(normalized < 0) or np.any(normalized > 1):
            raise ValueError("point must be normalized inside the domain")
        position = normalized * np.asarray([nx, ny, nz])
        cell = np.minimum(np.floor(position).astype(int), [nx-1, ny-1, nz-1])
        local = position - cell
        displacement = np.zeros(3)
        for corner in _CORNERS:
            weight = np.prod(np.where(corner, local, 1-local))
            i, j, k = cell + corner
            node = (k * (ny+1) + j) * (nx+1) + i
            displacement += weight * solution[3*node:3*node+3]
        point_result["point_displacement"] = displacement.tolist()
    gradient_result = {}
    if return_gradient:
        if material_scales is not None or solid_mask is not None or material_poisson is not None:
            raise ValueError("gradient reference requires uniform material parameters")
        kk, jj, ii = np.indices((nz, ny, nx), dtype=np.int64)
        origins = np.stack((ii.ravel(), jj.ravel(), kk.ravel()), axis=1)
        nodes = origins[:, None, :] + _CORNERS[None, :, :]
        node_ids = (nodes[:, :, 2]*(ny+1)+nodes[:, :, 1])*(nx+1)+nodes[:, :, 0]
        dofs = (3*node_ids[:, :, None]+np.arange(3)).reshape(-1, 24)
        local = solution[dofs]
        energy = np.einsum("ci,ij,cj->c", local, element, local)
        gradient_result["physical_gradient"] = (
            -young*(1.-floor)*penalty*density.ravel()**(penalty-1)*energy
        ).reshape(density.shape)
    return {
        "compliance": float(rhs @ solution),
        "global_dofs": size,
        "free_dofs": int(free.size),
        "cg_iterations": iterations,
        "relative_free_residual": relative_free_residual,
        "applied_force_xyz": applied_force.tolist(),
        "support_reaction_xyz": support_reaction.tolist(),
        "relative_force_imbalance": force_imbalance,
        "applied_moment_xyz": applied_moment.tolist(),
        "support_reaction_moment_xyz": support_moment.tolist(),
        "relative_moment_imbalance": moment_imbalance,
        **point_result,
        **load_metrics,
        **gradient_result,
    }


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("--density-field", type=Path,
                        help="optimized density VTU; defaults to uniform initial design")
    parser.add_argument("--optimization-summary", type=Path,
                        help="optional TO_D2 optimization summary JSON")
    parser.add_argument("--phase", choices=("initial", "final"), default="final")
    parser.add_argument("--tolerance", type=float, default=2e-6)
    parser.add_argument("--cg-tolerance", type=float, default=1e-10)
    parser.add_argument("--maximum-iterations", type=int, default=3000)
    args = parser.parse_args()
    if not math.isfinite(args.tolerance) or args.tolerance <= 0.0:
        parser.error("comparison tolerance must be finite and positive")
    if not math.isfinite(args.cg_tolerance) or args.cg_tolerance <= 0.0:
        parser.error("CG tolerance must be finite and positive")
    if args.maximum_iterations <= 0:
        parser.error("maximum CG iterations must be positive")
    case = json.loads(args.case.read_text(encoding="utf-8"))
    if (case.get("physics") != "elasticity" or case.get("dimension") != 3 or
            case.get("benchmark") != "cantilever" or
            case.get("discretization", {}).get("polynomial_degree", 1) != 1):
        parser.error("reference accepts only 3D Q1 cantilever elasticity cases")
    if args.density_field:
        grid = read_vtu_density_3d(args.density_field)
        expected_shape = (case["mesh"]["nz"], case["mesh"]["ny"], case["mesh"]["nx"])
        if (grid.nx, grid.ny, grid.nz) != (expected_shape[2], expected_shape[1], expected_shape[0]):
            parser.error("density VTU grid does not match the case mesh")
        mesh = case["mesh"]
        expected_origin = tuple(float(v) for v in mesh.get("origin", (0.0, 0.0, 0.0)))
        expected_spacing = tuple(float(mesh[key]) / int(mesh[count]) for key, count in (
            ("width", "nx"), ("height", "ny"), ("depth", "nz")))
        coordinate_scale = max(1.0, *(abs(v) for v in expected_origin),
                               *(abs(v) for v in expected_spacing))
        coordinate_tolerance = 1e-10 * coordinate_scale
        if (any(abs(a - b) > coordinate_tolerance
                for a, b in zip(grid.origin, expected_origin)) or
                any(abs(a - b) > coordinate_tolerance
                    for a, b in zip(grid.spacing, expected_spacing))):
            parser.error("density VTU coordinates do not match the case mesh")
        density = np.asarray(grid.density, dtype=np.float64)
        density_mean = float(np.mean(density))
        density_hash = _sha256(args.density_field)
    else:
        density_mean = float(case["optimization"]["volume_fraction"])
        density = np.full((case["mesh"]["nz"], case["mesh"]["ny"],
                           case["mesh"]["nx"]), density_mean, dtype=np.float64)
        density_hash = None
    result = solve(case, density, args.cg_tolerance, args.maximum_iterations)
    result.update({
        "reference": "independent_numpy_scipy_q1_3d_elasticity",
        "case": case["name"],
        "mesh": [case["mesh"]["nx"], case["mesh"]["ny"], case["mesh"]["nz"]],
        "density_mean": density_mean,
        "density_field_sha256": density_hash,
        "comparison": "not requested",
    })
    if args.optimization_summary:
        summary = json.loads(args.optimization_summary.read_text(encoding="utf-8"))
        key = f"{args.phase}_objective"
        if key not in summary:
            key = f"{args.phase}_compliance"
        expected = float(summary[key])
        error = abs(result["compliance"] - expected) / max(
            abs(expected), np.finfo(float).tiny)
        result["comparison"] = {
            "phase": args.phase,
            "to_d2_compliance": expected,
            "relative_error": error,
            "tolerance": args.tolerance,
            "status": "pass" if error <= args.tolerance else "fail",
        }
        if error > args.tolerance:
            print(json.dumps(result, indent=2, sort_keys=True))
            raise SystemExit(
                f"independent 3D response differs from TO_D2 by {error:.3e} "
                f"(tolerance {args.tolerance:.3e})"
            )
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

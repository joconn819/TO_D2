#!/usr/bin/env python3
"""Independent sparse Q1 plane-stress reference for the full-MBB adaptation.

The supported cases are the 12x4 smoke and the 60x20, 120x40 and 240x80 refined runs.
Densities are physical cell values in ``[y, x]`` order and use SIMP with p=3
and Emin/E0=1e-3. The script solves the full-material solid, the case's
uniform initial design, and a supplied archived physical density field. It
uses only NumPy/SciPy for the FE solve and has no
dependency on the TO_D2 application or deal.II.

Dependencies: NumPy and SciPy (see ``reference-requirements.txt``). Its small
VTU reader decodes the inline zlib-compressed density, points, and connectivity
without VTK; CSV and NumPy arrays are also accepted.
"""

from __future__ import annotations

import argparse
import base64
import hashlib
import json
import struct
import xml.etree.ElementTree as ET
import zlib
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


ROOT = Path(__file__).resolve().parents[1]
CASE = ROOT / "cases" / "mbb-full-center-load-adaptation-smoke.json"
DEFAULT_DENSITY = ROOT / "benchmarks" / "data" / "mbb-full-12x4-optimized-density.csv"
DEFAULT_OUTPUT = ROOT / "benchmarks" / "data" / "mbb-full-12x4-independent-reference.json"
RUN_DIRECTORY = (ROOT / "docs/assets/data/mbb-full-adaptation-smoke/"
                 "mbb-full-center-load-adaptation-12x4-20261210")
DEFAULT_SUMMARY = RUN_DIRECTORY / "mbb-full-center-load-adaptation-smoke.optimization.json"
DEFAULT_RESOLVED = RUN_DIRECTORY / "mbb-full-center-load-adaptation-smoke.resolved.json"


def _local_stiffness(hx: float, hy: float, young: float,
                     poisson: float, density: float,
                     penalty: float = 3.0,
                     minimum_stiffness_ratio: float = 1e-3) -> np.ndarray:
    """Integrate one bilinear quadrilateral with 2x2 Gauss quadrature."""
    effective_young = minimum_stiffness_ratio + (
        1.0 - minimum_stiffness_ratio
    ) * density**penalty
    constitutive = effective_young / (1.0 - poisson**2) * np.array(
        [[1.0, poisson, 0.0],
         [poisson, 1.0, 0.0],
         [0.0, 0.0, (1.0 - poisson) / 2.0]], dtype=np.float64
    ) * young
    gauss = (-1.0 / np.sqrt(3.0), 1.0 / np.sqrt(3.0))
    stiffness = np.zeros((8, 8), dtype=np.float64)
    # Local nodes: bottom-left, bottom-right, top-right, top-left.
    signs = ((-1.0, -1.0), (1.0, -1.0),
             (1.0, 1.0), (-1.0, 1.0))
    jacobian = hx * hy / 4.0
    for xi in gauss:
        for eta in gauss:
            b = np.zeros((3, 8), dtype=np.float64)
            for node, (sx, sy) in enumerate(signs):
                dndx = sx * (1.0 + sy * eta) / (2.0 * hx)
                dndy = sy * (1.0 + sx * xi) / (2.0 * hy)
                ux, uy = 2 * node, 2 * node + 1
                b[0, ux] = dndx
                b[1, uy] = dndy
                b[2, ux] = dndy
                b[2, uy] = dndx
            stiffness += (b.T @ constitutive @ b) * jacobian
    return stiffness


def solve_full_mbb_q1(
    density: np.ndarray,
    *,
    width: float = 3.0,
    height: float = 1.0,
    young: float = 1.0,
    poisson: float = 0.3,
    point_force: float = -1.0,
    penalty: float = 3.0,
    minimum_stiffness_ratio: float = 1e-3,
    solid_mask: np.ndarray | None = None,
) -> dict[str, float | int]:
    """Return compliance, reactions, and residual for the full-MBB setting.

    The top-center y displacement receives ``point_force``. The bottom-left
    corner is pinned in x and y; the bottom-right corner is a vertical roller.
    The rectangle uses plane-stress elasticity and has no symmetry boundary.
    """
    rho = np.asarray(density, dtype=np.float64)
    if rho.ndim != 2 or min(rho.shape) < 1:
        raise ValueError("density must be a non-empty [ny, nx] array")
    if not np.all(np.isfinite(rho)) or np.any(rho < 0.0) or np.any(rho > 1.0):
        raise ValueError("density values must be finite and in [0, 1]")
    ny, nx = rho.shape
    if solid_mask is not None:
        solid_mask = np.asarray(solid_mask)
        if solid_mask.shape != rho.shape or not np.all((solid_mask == 0) | (solid_mask == 1)):
            raise ValueError("solid mask must be binary and match density")
        solid_mask = solid_mask.astype(bool)
        if not (solid_mask[0, 0] and solid_mask[0, -1] and
                solid_mask[-1, nx//2-1] and solid_mask[-1, nx//2]):
            raise ValueError("solid mask must retain supports and load")
        if not np.all(rho[solid_mask] == 1):
            raise ValueError("solid cells require full material density")
    if nx % 2:
        raise ValueError("full-MBB center point load requires even nx")
    if (width <= 0.0 or height <= 0.0 or young <= 0.0 or
            not -1.0 < poisson < 1.0 or point_force >= 0.0 or
            penalty <= 0.0 or not 0.0 < minimum_stiffness_ratio < 1.0):
        raise ValueError("invalid full-MBB geometry, material, or load")

    n_nodes = (nx + 1) * (ny + 1)
    n_dofs = 2 * n_nodes
    hx, hy = width / nx, height / ny
    # Uniform Q1 cells have 64 local stiffness entries each.
    cell_count = nx * ny if solid_mask is None else int(solid_mask.sum())
    rows = np.empty(cell_count * 64, dtype=np.int64)
    cols = np.empty_like(rows)
    values = np.empty(rows.size, dtype=np.float64)
    cursor = 0
    for ix in range(nx):
        for iy in range(ny):
            if solid_mask is not None and not solid_mask[iy, ix]:
                continue
            nodes = (
                ix * (ny + 1) + iy,
                (ix + 1) * (ny + 1) + iy,
                (ix + 1) * (ny + 1) + iy + 1,
                ix * (ny + 1) + iy + 1,
            )
            dofs = np.asarray(
                [2 * node + component for node in nodes
                 for component in (0, 1)], dtype=np.int64
            )
            local = _local_stiffness(
                hx, hy, young, poisson, float(rho[iy, ix]), penalty,
                minimum_stiffness_ratio
            )
            rows[cursor:cursor + 64] = np.repeat(dofs, 8)
            cols[cursor:cursor + 64] = np.tile(dofs, 8)
            values[cursor:cursor + 64] = local.ravel()
            cursor += 64

    matrix = coo_matrix((values, (rows, cols)), shape=(n_dofs, n_dofs)).tocsr()
    matrix.sum_duplicates()
    force = np.zeros(n_dofs, dtype=np.float64)
    center_top_node = (nx // 2) * (ny + 1) + ny
    force[2 * center_top_node + 1] = point_force
    bottom_left = 0
    bottom_right = nx * (ny + 1)
    fixed = np.asarray((2 * bottom_left, 2 * bottom_left + 1,
                        2 * bottom_right + 1), dtype=np.int64)
    free_mask = np.ones(n_dofs, dtype=bool)
    if solid_mask is not None:
        free_mask = matrix.diagonal() > 0
    free_mask[fixed] = False
    free = np.flatnonzero(free_mask)
    displacement = np.zeros(n_dofs, dtype=np.float64)
    displacement[free] = spsolve(matrix[free, :][:, free], force[free])
    residual = matrix @ displacement - force
    applied_dofs = np.flatnonzero(force)
    compliance = float(force @ displacement)
    free_residual = float(
        np.linalg.norm(residual[free]) /
        max(1.0, np.linalg.norm(force[free]))
    )
    vertical_reaction = float(residual[[2 * bottom_left + 1,
                                        2 * bottom_right + 1]].sum())
    horizontal_reaction = float(residual[2 * bottom_left])
    return {
        "nx": nx,
        "ny": ny,
        "degrees_of_freedom": n_dofs,
        "free_degrees_of_freedom": int(free.size),
        "constrained_degrees_of_freedom": int(fixed.size),
        "compliance": compliance,
        "density_volume_fraction": float(rho.mean() if solid_mask is None else solid_mask.mean()),
        "relative_free_residual": free_residual,
        "load_point_x": width / 2.0,
        "load_point_y": height,
        "applied_vertical_force": float(force[applied_dofs].sum()),
        "vertical_support_reaction": vertical_reaction,
        "relative_vertical_force_imbalance": float(
            abs(vertical_reaction + point_force) /
            max(1.0, abs(point_force))
        ),
        "horizontal_support_reaction": horizontal_reaction,
    }


def _read_density(path: Path, nx: int, ny: int,
                  width: float, height: float) -> np.ndarray:
    if path.suffix.lower() == ".npy":
        density = np.load(path, allow_pickle=False)
    elif path.suffix.lower() == ".csv":
        density = np.loadtxt(path, delimiter=",")
    else:
        density = _read_vtu_density(path, nx, ny, width, height)
    density = np.asarray(density, dtype=np.float64)
    if density.shape != (ny, nx):
        raise ValueError(f"expected density shape {(ny, nx)}, got {density.shape}")
    return density


def _decode_vtu_array(array: ET.Element) -> np.ndarray:
    """Decode a single-block zlib-compressed inline VTU DataArray."""
    if array.attrib.get("format") != "binary":
        raise ValueError("reference reader requires inline binary VTU arrays")
    payload = "".join((array.text or "").split())
    # deal.II/VTK inline output base64-encodes the compression header and
    # compressed data separately, so the first padding marker divides them.
    encoded_header, encoded_body = payload.split("==", 1)
    header = base64.b64decode(encoded_header + "==")
    if len(header) < 16 or len(header) % 4:
        raise ValueError("invalid compressed VTU header")
    words = struct.unpack("<" + "I" * (len(header) // 4), header)
    blocks, block_size, last_block_size = words[:3]
    compressed_sizes = words[3:]
    if blocks != len(compressed_sizes):
        raise ValueError("VTU header block count does not match size table")
    body = base64.b64decode(encoded_body)
    decoded_blocks = []
    offset = 0
    for size in compressed_sizes:
        decoded_blocks.append(zlib.decompress(body[offset:offset + size]))
        offset += size
    if offset != len(body):
        raise ValueError("VTU compressed array has trailing bytes")
    raw = b"".join(decoded_blocks)
    expected_size = (blocks - 1) * block_size + last_block_size
    if len(raw) != expected_size:
        raise ValueError("VTU decoded array has an unexpected size")
    dtypes = {"Float32": "<f4", "Float64": "<f8",
              "Int32": "<i4", "UInt8": "u1"}
    try:
        dtype = dtypes[array.attrib["type"]]
    except KeyError as error:
        raise ValueError(f"unsupported VTU scalar type {error}") from error
    return np.frombuffer(raw, dtype=dtype).copy()


def _read_vtu_density(path: Path, nx: int, ny: int,
                      width: float, height: float) -> np.ndarray:
    root = ET.parse(path).getroot()
    piece = root.find(".//Piece")
    if piece is None or int(piece.attrib["NumberOfCells"]) != nx * ny:
        raise ValueError("VTU cell count does not match requested structured grid")
    points_array = piece.find("./Points/DataArray")
    density_array = piece.find("./PointData/DataArray[@Name='density']")
    cells = piece.find("./Cells")
    if points_array is None or density_array is None or cells is None:
        raise ValueError("VTU must contain points, connectivity, and point density")
    cell_arrays = {array.attrib.get("Name"): array for array in cells}
    coordinates = _decode_vtu_array(points_array).reshape(-1, 3)
    point_density = _decode_vtu_array(density_array)
    connectivity = _decode_vtu_array(cell_arrays["connectivity"]).astype(np.int64)
    offsets = _decode_vtu_array(cell_arrays["offsets"]).astype(np.int64)
    if point_density.size != coordinates.shape[0] or offsets.size != nx * ny:
        raise ValueError("VTU point or connectivity sizes are inconsistent")
    if not np.allclose(coordinates[:, 2], 0.0, atol=1e-7):
        raise ValueError("expected a planar two-dimensional VTU")
    x_min, x_max = coordinates[:, 0].min(), coordinates[:, 0].max()
    y_min, y_max = coordinates[:, 1].min(), coordinates[:, 1].max()
    coordinate_tolerance = max(width, height, 1.0) * 2e-7
    if (abs(x_max - x_min - width) > coordinate_tolerance or
            abs(y_max - y_min - height) > coordinate_tolerance):
        raise ValueError("VTU bounds do not match requested rectangle")
    dx, dy = width / nx, height / ny
    result = np.full((ny, nx), np.nan, dtype=np.float64)
    begin = 0
    for end in offsets:
        ids = connectivity[begin:end]
        begin = int(end)
        if ids.size != 4:
            raise ValueError("VTU must contain linear quadrilateral cells")
        cell_points = coordinates[ids]
        xmin, xmax = cell_points[:, 0].min(), cell_points[:, 0].max()
        ymin, ymax = cell_points[:, 1].min(), cell_points[:, 1].max()
        if (abs(xmax - xmin - dx) > coordinate_tolerance or
                abs(ymax - ymin - dy) > coordinate_tolerance):
            raise ValueError("VTU cell is not a uniform rectangle")
        ix = int(round((0.5 * (xmin + xmax) - x_min) / dx - 0.5))
        iy = int(round((0.5 * (ymin + ymax) - y_min) / dy - 0.5))
        values = point_density[ids]
        if np.ptp(values) > 2e-6:
            raise ValueError("density is not constant over each Q1 cell")
        if not (0 <= ix < nx and 0 <= iy < ny) or np.isfinite(result[iy, ix]):
            raise ValueError("VTU cells do not map one-to-one to the expected grid")
        result[iy, ix] = float(np.mean(values))
    if not np.all(np.isfinite(result)):
        raise ValueError("VTU does not cover the complete structured grid")
    return result


def build_reference(density_path: Path, *, case_path: Path = CASE,
                    summary_path: Path = DEFAULT_SUMMARY,
                    resolved_path: Path = DEFAULT_RESOLVED) -> dict[str, object]:
    case = json.loads(case_path.read_text(encoding="utf-8"))
    resolved = json.loads(resolved_path.read_text(encoding="utf-8"))
    if (case["physics"] != "elasticity" or
            case["benchmark"] != "mbb_full" or
            resolved["physics"] != "elasticity" or
            resolved["benchmark"] != "mbb_full" or
            resolved["discretization"]["polynomial_degree"] != 1 or
            resolved["optimization"]["material_interpolation"] != "SIMP"):
        raise ValueError("reference requires a Q1 SIMP full-MBB elasticity case")
    mesh, material, load, optimization = (
        resolved["mesh"], resolved["material"], resolved["load"],
        resolved["optimization"]
    )
    nx, ny = mesh["nx"], mesh["ny"]
    if (nx, ny) not in {(12, 4), (60, 20), (120, 40), (240, 80)}:
        raise ValueError(
            "this reference is restricted to the 12x4, 60x20, 120x40, and 240x80 cases"
        )
    density = _read_density(density_path, nx, ny, mesh["width"], mesh["height"])
    full_material = solve_full_mbb_q1(
        np.ones((ny, nx), dtype=np.float64),
        width=mesh["width"], height=mesh["height"],
        young=material["young_modulus"], poisson=material["poisson_ratio"],
        point_force=load["point_force"], penalty=optimization["penalty"],
        minimum_stiffness_ratio=optimization["minimum_stiffness_ratio"],
    )
    initial_design = solve_full_mbb_q1(
        np.full((ny, nx), optimization["volume_fraction"], dtype=np.float64),
        width=mesh["width"], height=mesh["height"],
        young=material["young_modulus"], poisson=material["poisson_ratio"],
        point_force=load["point_force"], penalty=optimization["penalty"],
        minimum_stiffness_ratio=optimization["minimum_stiffness_ratio"],
    )
    optimized = solve_full_mbb_q1(
        density,
        width=mesh["width"], height=mesh["height"],
        young=material["young_modulus"], poisson=material["poisson_ratio"],
        point_force=load["point_force"], penalty=optimization["penalty"],
        minimum_stiffness_ratio=optimization["minimum_stiffness_ratio"],
    )
    archived = json.loads(summary_path.read_text(encoding="utf-8"))
    def relative_difference(reference: float, application: float) -> float:
        return abs(reference - application) / max(1.0, abs(application))

    initial_difference = relative_difference(
        initial_design["compliance"], archived["initial_objective"]
    )
    optimized_difference = relative_difference(
        optimized["compliance"], archived["final_objective"]
    )
    for name, solution in (("full material", full_material),
                           ("uniform initial design", initial_design),
                           ("optimized field", optimized)):
        if (solution["relative_free_residual"] > 1e-9 or
                solution["relative_vertical_force_imbalance"] > 1e-9 or
                abs(solution["horizontal_support_reaction"]) > 1e-8):
            raise RuntimeError(f"{name} reference failed residual or reaction checks")
    if max(initial_difference, optimized_difference) > 2e-6:
        raise RuntimeError(
            "independent/application compliance mismatch exceeds 2e-6: "
            f"initial={initial_difference:.6g}, optimized={optimized_difference:.6g}"
        )

    return {
        "schema_version": 1,
        "classification": "internal adaptation; not a literature reproduction",
        "case": str(case_path.relative_to(ROOT)
                    if case_path.is_relative_to(ROOT) else case_path),
        "density_source": str(density_path.relative_to(ROOT)
                               if density_path.is_relative_to(ROOT)
                               else density_path),
        "density_sha256": hashlib.sha256(density_path.read_bytes()).hexdigest(),
        "density_order": "[y, x] physical cell density",
        "finite_element": "Q1 plane stress, 2x2 Gauss integration",
        "material_interpolation": {
            "law": "SIMP",
            "penalty": optimization["penalty"],
            "minimum_stiffness_ratio": optimization["minimum_stiffness_ratio"],
        },
        "supports": {
            "bottom_left": ["ux=0", "uy=0"],
            "bottom_right": ["uy=0"],
        },
        "load": {
            "point": [mesh["width"] / 2.0, mesh["height"]],
            "direction": "negative y",
            "force": load["point_force"],
        },
        "application_initial_compliance": archived["initial_objective"],
        "application_final_compliance": archived["final_objective"],
        "application_iterations": archived["iterations"],
        "application_stop_reason": archived["stop_reason"],
        "full_material_solid_reference": full_material,
        "initial_uniform_design_reference": initial_design,
        "optimized_density_reference": optimized,
        "relative_compliance_difference_initial": initial_difference,
        "relative_compliance_difference_optimized": optimized_difference,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("density", nargs="?", type=Path,
                        default=DEFAULT_DENSITY,
                        help="physical cell density in CSV/NPY/VTU format")
    parser.add_argument("--case", type=Path, default=CASE,
                        help="frozen case JSON matching the density field")
    parser.add_argument("--application-summary", type=Path, default=DEFAULT_SUMMARY,
                        help="archived application optimization JSON")
    parser.add_argument("--resolved-case", type=Path, default=DEFAULT_RESOLVED,
                        help="resolved case JSON used for defaults and settings")
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    result = build_reference(
        args.density,
        case_path=args.case,
        summary_path=args.application_summary,
        resolved_path=args.resolved_case,
    )
    rendered = json.dumps(result, indent=2, sort_keys=True) + "\n"
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
    print(rendered, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

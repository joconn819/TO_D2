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
import base64
import json
import math
import struct
import zlib
from functools import lru_cache
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.interpolate import RegularGridInterpolator


@lru_cache(maxsize=256)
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


def _decode_vtu_array(data_array: ET.Element, compressor: str | None,
                      header_type: str = "UInt32") -> np.ndarray:
    """Decode a numeric ASCII or zlib-compressed inline-binary VTU array."""
    vtk_types = {
        "Float32": ("f", np.float32), "Float64": ("d", np.float64),
        "Int32": ("i", np.int32), "UInt32": ("I", np.uint32),
        "Int64": ("q", np.int64), "UInt64": ("Q", np.uint64),
        "UInt8": ("B", np.uint8), "Int8": ("b", np.int8),
    }
    type_name = data_array.attrib.get("type")
    if type_name not in vtk_types:
        raise ValueError(f"unsupported VTU data type: {type_name}")
    struct_type, numpy_type = vtk_types[type_name]
    if data_array.attrib.get("format", "ascii") == "ascii":
        return np.fromstring(data_array.text or "", sep=" ", dtype=numpy_type)
    if data_array.attrib.get("format") != "binary":
        raise ValueError("only inline ASCII and binary VTU arrays are supported")
    encoded = "".join((data_array.text or "").split())
    if header_type != "UInt32":
        raise ValueError(f"unsupported VTU header type: {header_type}")
    if compressor == "vtkZLibDataCompressor":
        if len(encoded) < 8:
            raise ValueError("truncated compressed VTU array header")
        nblocks = struct.unpack_from("<I", base64.b64decode(encoded[:8]))[0]
        header_bytes = 4 * (3 + nblocks)
        header_chars = 4 * math.ceil(header_bytes / 3)
        if len(encoded) < header_chars:
            raise ValueError("truncated compressed VTU block header")
        header_raw = base64.b64decode(encoded[:header_chars])
        header = struct.unpack_from("<" + "I" * (3 + nblocks), header_raw)
        _nblocks, block_size, last_block_size, *compressed_sizes = header
        payload = base64.b64decode(encoded[header_chars:])
        offset = 0
        blocks = []
        for compressed_size in compressed_sizes:
            block = payload[offset:offset + compressed_size]
            if len(block) != compressed_size:
                raise ValueError("truncated compressed VTU payload")
            blocks.append(zlib.decompress(block))
            offset += compressed_size
        expected_bytes = (nblocks - 1) * block_size + last_block_size
        raw = b"".join(blocks)
        if len(raw) != expected_bytes:
            raise ValueError("decompressed VTU array has an unexpected length")
    elif compressor is None:
        raw_encoded = base64.b64decode(encoded)
        if len(raw_encoded) < 4:
            raise ValueError("truncated inline-binary VTU array")
        byte_count = struct.unpack_from("<I", raw_encoded)[0]
        raw = raw_encoded[4:4 + byte_count]
        if len(raw) != byte_count:
            raise ValueError("truncated inline-binary VTU payload")
    else:
        raise ValueError(f"unsupported VTU compressor: {compressor}")
    if len(raw) % np.dtype(numpy_type).itemsize:
        raise ValueError("VTU payload byte count does not match data type")
    values = struct.unpack("<" + struct_type * (len(raw) // struct.calcsize(struct_type)), raw)
    return np.asarray(values, dtype=numpy_type)


def read_density_vtu(path: Path, case: dict) -> np.ndarray:
    """Read a 2D deal.II VTU density field and map cells by physical centers."""
    root = ET.parse(path).getroot()
    compressor = root.get("compressor")
    header_type = root.get("header_type", "UInt32")
    piece = root.find(".//Piece")
    if piece is None:
        raise ValueError("VTU has no UnstructuredGrid Piece")
    nx, ny = int(case["mesh"]["nx"]), int(case["mesh"]["ny"])
    mesh = case["mesh"]
    width, height = float(mesh["width"]), float(mesh["height"])
    origin = case["mesh"].get("origin", [0.0, 0.0])
    x0, y0 = float(origin[0]), float(origin[1])
    points_node = piece.find("./Points/DataArray")
    if points_node is None:
        raise ValueError("VTU has no points array")
    points_values = _decode_vtu_array(points_node, compressor, header_type)
    npoints = int(piece.attrib["NumberOfPoints"])
    ncomponents = int(points_node.get("NumberOfComponents", "3"))
    if points_values.size != npoints * ncomponents or ncomponents < 2:
        raise ValueError("VTU points array size is inconsistent")
    points = points_values.reshape(npoints, ncomponents)

    cells_node = piece.find("./Cells")
    if cells_node is None:
        raise ValueError("VTU has no cell connectivity")
    arrays = {a.get("Name"): _decode_vtu_array(a, compressor, header_type)
              for a in cells_node.findall("./DataArray")}
    if "connectivity" not in arrays or "offsets" not in arrays:
        raise ValueError("VTU cells need connectivity and offsets arrays")
    connectivity = arrays["connectivity"].astype(np.int64, copy=False)
    offsets = arrays["offsets"].astype(np.int64, copy=False)
    if offsets.size != int(piece.attrib["NumberOfCells"]):
        raise ValueError("VTU cell count and offsets do not match")
    point_density_node = piece.find("./PointData/DataArray[@Name='density']")
    cell_density_node = piece.find("./CellData/DataArray[@Name='density']")
    if point_density_node is not None:
        point_density = _decode_vtu_array(point_density_node, compressor, header_type)
        if point_density.size != npoints:
            raise ValueError("VTU point density array size is inconsistent")
        cell_density = None
    elif cell_density_node is not None:
        cell_density = _decode_vtu_array(cell_density_node, compressor, header_type)
        if cell_density.size != offsets.size:
            raise ValueError("VTU cell density array size is inconsistent")
        point_density = None
    else:
        raise ValueError("VTU has no density point or cell data")

    result = np.full((ny, nx), np.nan, dtype=np.float64)
    left = 0
    for cell_index, right in enumerate(offsets):
        ids = connectivity[left:int(right)]
        left = int(right)
        if ids.size != 4:
            raise ValueError("expected four-node Q1 quadrilateral cells")
        cell_points = points[ids]
        cx = float((np.min(cell_points[:, 0]) + np.max(cell_points[:, 0])) / 2.0)
        cy = float((np.min(cell_points[:, 1]) + np.max(cell_points[:, 1])) / 2.0)
        i = int(round((cx - x0) / (width / nx) - 0.5))
        j = int(round((cy - y0) / (height / ny) - 0.5))
        if not (0 <= i < nx and 0 <= j < ny):
            raise ValueError(f"VTU cell center maps outside expected grid: {(cx, cy)}")
        if np.isfinite(result[j, i]):
            raise ValueError(f"multiple VTU cells map to logical cell {(i, j)}")
        value = float(cell_density[cell_index]) if cell_density is not None else float(np.mean(point_density[ids]))
        if not np.isfinite(value) or value < -2e-6 or value > 1.0 + 2e-6:
            raise ValueError(f"invalid density {value} in VTU cell {cell_index}")
        result[j, i] = min(1.0, max(0.0, value))
    if not np.all(np.isfinite(result)):
        raise ValueError("VTU density does not cover the complete structured mesh")
    return result


def solve_load_case(case: dict, load_case: dict, density: float | np.ndarray,
                    material_scales=None, material_poisson=None, solid_mask=None,
                    return_gradient=False, return_displacement=False,
                    return_system=False) -> dict:
    nx, ny = int(case["mesh"]["nx"]), int(case["mesh"]["ny"])
    width, height = float(case["mesh"]["width"]), float(case["mesh"]["height"])
    dx, dy = width / nx, height / ny
    material = case["material"]
    young = float(material["young_modulus"])
    poisson = float(material["poisson_ratio"])
    opt = case["optimization"]
    floor = float(opt.get("minimum_stiffness_ratio", 1e-3))
    penalty = float(opt.get("penalty", 3.0))
    density_field = np.asarray(density, dtype=np.float64)
    if density_field.ndim == 0:
        density_field = np.full((ny, nx), float(density_field))
    if density_field.shape != (ny, nx):
        raise ValueError(f"density field must have shape {(ny, nx)}")
    if not np.all(np.isfinite(density_field)) or np.any(density_field < 0.0) or np.any(density_field > 1.0):
        raise ValueError("density field values must be finite and in [0, 1]")
    if material_poisson is not None and (
            material_poisson.shape != (ny, nx) or
            not np.all(np.isfinite(material_poisson)) or
            np.any(material_poisson <= -1) or np.any(material_poisson >= .5)):
        raise ValueError("invalid regional Poisson ratios")
    if solid_mask is not None and (solid_mask.shape != (ny, nx) or solid_mask.dtype != np.bool_):
        raise ValueError("solid mask must be boolean and match the mesh")

    n_nodes = (nx + 1) * (ny + 1)
    n_dofs = 2 * n_nodes
    rows: list[int] = []
    columns: list[int] = []
    values: list[float] = []
    for j in range(ny):
        for i in range(nx):
            rho = float(density_field[j, i])
            cell_young = floor * young + (young - floor * young) * rho**penalty
            if material_scales is not None:
                cell_young *= material_scales[j, i]
            if solid_mask is not None and not solid_mask[j, i]:
                cell_young = 0.0
            element = _element_stiffness(dx, dy, cell_young,
                                         poisson if material_poisson is None else material_poisson[j, i])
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
    origin = case["mesh"].get("origin", [0.0, 0.0])
    y0 = float(origin[1]) if len(origin) > 1 else 0.0
    patch_lower = y0 + height * (center - 0.5 * patch_width)
    patch_upper = y0 + height * (center + 0.5 * patch_width)
    for j in range(ny):
        cell_lower = y0 + j * dy
        cell_upper = y0 + (j + 1) * dy
        segment_lower = max(cell_lower, patch_lower)
        segment_upper = min(cell_upper, patch_upper)
        if segment_upper <= segment_lower:
            continue
        segment_length = segment_upper - segment_lower
        bottom_weight = segment_length * (
            cell_upper - 0.5 * (segment_lower + segment_upper)
        ) / dy
        top_weight = segment_length - bottom_weight
        bottom_right = j * (nx + 1) + nx
        top_right = (j + 1) * (nx + 1) + nx
        rhs[2 * bottom_right + 1] += traction * bottom_weight
        rhs[2 * top_right + 1] += traction * top_weight

    if "body_force" in load_case:
        grid = load_case["body_force"]
        lower, upper = np.asarray(grid["lower"]), np.asarray(grid["upper"])
        gx = np.linspace(lower[0], upper[0], grid["nx"])
        gy = np.linspace(lower[1], upper[1], grid["ny"])
        field = RegularGridInterpolator(
            (gy, gx), np.asarray(grid["values"]).reshape(grid["ny"], grid["nx"], 2),
            bounds_error=True)
        x0 = float(origin[0])
        for j in range(ny):
            for i in range(nx):
                n0 = j*(nx+1)+i
                nodes = (n0, n0+1, n0+nx+1, n0+nx+2)
                for xi in (-1/np.sqrt(3), 1/np.sqrt(3)):
                    for eta in (-1/np.sqrt(3), 1/np.sqrt(3)):
                        shape = np.array([(1-xi)*(1-eta), (1+xi)*(1-eta),
                                          (1-xi)*(1+eta), (1+xi)*(1+eta)])/4
                        x = x0 + (i+(xi+1)/2)*dx
                        y = y0 + (j+(eta+1)/2)*dy
                        force = field((y, x))
                        for node, basis in zip(nodes, shape):
                            rhs[2*node:2*node+2] += basis*force*dx*dy/4

    fixed = np.asarray(
        [dof for j in range(ny + 1) for dof in (2 * j * (nx + 1),
                                                 2 * j * (nx + 1) + 1)],
        dtype=np.int64,
    )
    free = np.setdiff1d(np.flatnonzero(stiffness.diagonal() > 0), fixed)
    if np.any((stiffness.diagonal() <= 0) & (rhs != 0)):
        raise ValueError("load acts on a node outside the solid")
    displacement = np.zeros(n_dofs, dtype=np.float64)
    displacement[free] = spsolve(stiffness[free][:, free], rhs[free])
    equilibrium_residual = stiffness @ displacement - rhs
    applied_vertical_force = float(np.sum(rhs[1::2]))
    vertical_reaction = float(np.sum(equilibrium_residual[fixed[fixed % 2 == 1]]))
    free_residual = float(np.linalg.norm(equilibrium_residual[free]) /
                          max(np.linalg.norm(rhs[free]), np.finfo(float).tiny))
    force_imbalance = float(abs(vertical_reaction + applied_vertical_force) /
                            max(1.0, abs(applied_vertical_force)))
    result = {
        "compliance": float(rhs @ displacement),
        "relative_free_residual": free_residual,
        "applied_vertical_force": applied_vertical_force,
        "vertical_support_reaction": vertical_reaction,
        "relative_vertical_force_imbalance": force_imbalance,
    }
    if return_gradient:
        gradient = np.zeros((ny, nx))
        for j in range(ny):
            for i in range(nx):
                n0 = j * (nx + 1) + i
                nodes = (n0, n0 + 1, n0 + nx + 1, n0 + nx + 2)
                dofs = [d for node in nodes for d in (2 * node, 2 * node + 1)]
                rho = density_field[j, i]
                derivative = young * (1 - floor) * penalty * rho**(penalty - 1)
                if material_scales is not None:
                    derivative *= material_scales[j, i]
                if solid_mask is not None and not solid_mask[j, i]:
                    derivative = 0.0
                unit = _element_stiffness(dx, dy, 1.0,
                                          poisson if material_poisson is None else material_poisson[j, i])
                gradient[j, i] = -derivative * (displacement[dofs] @ unit @ displacement[dofs])
        result["gradient"] = gradient
    if return_displacement:
        result["displacement"] = displacement
    if return_system:
        result.update(stiffness=stiffness, free_dofs=free, displacement=displacement)
    return result


def evaluate(case_path: Path, density: float | np.ndarray, density_field_path: Path | None = None) -> dict:
    case = json.loads(case_path.read_text(encoding="utf-8"))
    if (case.get("physics") != "elasticity" or case.get("dimension") != 2 or
            case.get("response", {}).get("type") != "compliance" or
            case.get("optimization", {}).get("material_interpolation", "SIMP") != "SIMP"):
        raise ValueError("reference accepts only 2D SIMP elasticity compliance cases")
    load_cases = case.get("load", {}).get("cases", [])
    if len(load_cases) < 2:
        raise ValueError("reference requires at least two declared load cases")
    if isinstance(density, np.ndarray):
        if density.shape != (int(case["mesh"]["ny"]), int(case["mesh"]["nx"])):
            raise ValueError("density field shape does not match case mesh")
        density_mean = float(np.mean(density))
    else:
        if not (0.0 < density <= 1.0):
            raise ValueError("uniform density must lie in (0, 1]")
        density_mean = float(density)
    responses = []
    for load_case in load_cases:
        solved = solve_load_case(case, load_case, density)
        responses.append({
            "name": load_case["name"],
            "weight": float(load_case["weight"]),
            **solved,
        })
    aggregate = sum(item["weight"] * item["compliance"] for item in responses)
    result = {
        "reference": "independent_q1_plane_strain_sparse_fem",
        "case": case["name"],
        "mesh": [int(case["mesh"]["nx"]), int(case["mesh"]["ny"])],
        "density_mean": density_mean,
        "per_load_case": responses,
        "weighted_compliance": aggregate,
    }
    if isinstance(density, np.ndarray):
        result["density_field"] = str(density_field_path)
        result["density_min"] = float(np.min(density))
        result["density_max"] = float(np.max(density))
        result["density_gray_fraction_0.05_0.95"] = float(np.mean((density > 0.05) & (density < 0.95)))
    else:
        result["uniform_density"] = float(density)
    result["max_relative_free_residual"] = max(x["relative_free_residual"] for x in responses)
    result["max_relative_vertical_force_imbalance"] = max(x["relative_vertical_force_imbalance"] for x in responses)
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("--density", type=float,
                        help="uniform design density; defaults to case volume fraction")
    parser.add_argument("--density-field", type=Path,
                        help="optimized density VTU to evaluate instead of a uniform field")
    parser.add_argument("--optimization-summary", type=Path,
                        help="optional TO_D2 optimization JSON to compare per-load and aggregate responses")
    parser.add_argument("--phase", choices=("initial", "final"), default="initial",
                        help="summary response phase used for comparison (default: initial)")
    parser.add_argument("--tolerance", type=float, default=2e-6)
    args = parser.parse_args()
    case_data = json.loads(args.case.read_text(encoding="utf-8"))
    density: float | np.ndarray = args.density
    if args.density_field:
        if args.density is not None:
            parser.error("--density and --density-field are mutually exclusive")
        density = read_density_vtu(args.density_field, case_data)
    elif density is None:
        density = float(case_data["optimization"]["volume_fraction"])
    result = evaluate(args.case, density, args.density_field)
    for load_case, response in zip(case_data["load"]["cases"],
                                   result["per_load_case"]):
        patch = load_case["patch"]
        expected_force = (
            float(load_case["vertical_traction"])
            * float(patch["width_y"])
            * float(case_data["mesh"]["height"])
        )
        if not math.isclose(response["applied_vertical_force"], expected_force,
                            rel_tol=1e-12, abs_tol=1e-12):
            raise SystemExit(
                f"{load_case['name']} force resultant mismatch: "
                f"FE={response['applied_vertical_force']:.16g}, "
                f"expected={expected_force:.16g}"
            )
    result["comparison"] = "not requested"
    if args.optimization_summary:
        summary = json.loads(args.optimization_summary.read_text(encoding="utf-8"))
        observed = summary.get("load_case_responses", [])
        by_name = {item["name"]: item for item in observed}
        errors = []
        for item in result["per_load_case"]:
            if item["name"] not in by_name:
                raise SystemExit(f"missing TO_D2 load response: {item['name']}")
            expected = float(by_name[item["name"]][f"{args.phase}_compliance"])
            relative = abs(expected - item["compliance"]) / max(1.0, abs(expected))
            errors.append(relative)
            if relative > args.tolerance:
                raise SystemExit(
                    f"{item['name']} reference mismatch: FE={item['compliance']:.16g}, "
                    f"TO_D2={expected:.16g}, relative error={relative:.3e}"
                )
        expected_aggregate = float(summary[f"{args.phase}_objective"])
        aggregate_error = abs(expected_aggregate - result["weighted_compliance"]) / max(
            1.0, abs(expected_aggregate)
        )
        if aggregate_error > args.tolerance:
            raise SystemExit(
                f"weighted reference mismatch: FE={result['weighted_compliance']:.16g}, "
                f"TO_D2={expected_aggregate:.16g}, relative error={aggregate_error:.3e}"
            )
        result["comparison"] = {
            "status": "pass",
            "per_load_case_max_relative_error": max(errors, default=0.0),
            "weighted_compliance_relative_error": aggregate_error,
            "tolerance": args.tolerance,
            "phase": args.phase,
        }
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

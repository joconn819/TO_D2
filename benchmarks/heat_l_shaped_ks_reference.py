#!/usr/bin/env python3
"""Independent Q1 heat/KS reference for the imported L-shaped case.

The frozen physical density is read from a deal.II VTU field.  This reference
parses the ASCII Gmsh quad/line records, assembles its own Q1 FEM system, and
solves it with SciPy sparse direct algebra.  A refined Gmsh mesh receives a
piecewise-constant prolongation of that physical density field, keeping the
PDE refinement separate from the optimizer's design filter.
"""

from __future__ import annotations

import argparse
import base64
import json
import math
import struct
import xml.etree.ElementTree as ET
import zlib
from pathlib import Path

import numpy as np
import scipy
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


def decode_vtk_array(node: ET.Element) -> np.ndarray:
    dtype_map = {
        "Float32": "<f4", "Float64": "<f8", "Int32": "<i4",
        "UInt8": "u1", "UInt32": "<u4",
    }
    dtype = dtype_map[node.attrib["type"]]
    text = "".join((node.text or "").split())
    if node.attrib.get("format") == "ascii":
        return np.fromstring(text, sep=" ", dtype=dtype)
    if node.attrib.get("format") != "binary":
        raise ValueError(f"unsupported VTU DataArray format: {node.attrib.get('format')}")
    header_end = text.find("==")
    if header_end < 0:
        raise ValueError("VTU compressed header is not 32-bit base64")
    header_end += 2
    header = base64.b64decode(text[:header_end])
    if len(header) != 16:
        raise ValueError(f"expected one four-word VTK block header, got {len(header)} bytes")
    blocks, block_size, last_size, compressed_size = struct.unpack("<4I", header)
    if blocks != 1:
        raise ValueError("reference parser currently expects one compressed VTK block")
    compressed = base64.b64decode(text[header_end:])
    if len(compressed) != compressed_size:
        raise ValueError("VTK compressed block length does not match its header")
    raw = zlib.decompress(compressed)
    expected_size = last_size if blocks else 0
    if len(raw) != expected_size or block_size < last_size:
        raise ValueError("VTK decompressed block length does not match its header")
    return np.frombuffer(raw, dtype=dtype)


def read_vtu_cell_density(path: Path) -> dict[tuple[int, int], float]:
    root = ET.parse(path).getroot()
    piece = root.find(".//Piece")
    if piece is None:
        raise ValueError("VTU has no unstructured-grid Piece")
    points_node = piece.find("./Points/DataArray")
    connectivity_node = piece.find("./Cells/DataArray[@Name='connectivity']")
    offsets_node = piece.find("./Cells/DataArray[@Name='offsets']")
    density_node = piece.find("./PointData/DataArray[@Name='density']")
    if any(node is None for node in
           (points_node, connectivity_node, offsets_node, density_node)):
        raise ValueError("VTU needs Points, quad connectivity, offsets, and point density")
    points = decode_vtk_array(points_node).reshape(-1, 3).astype(np.float64)
    connectivity = decode_vtk_array(connectivity_node).astype(np.int64)
    offsets = decode_vtk_array(offsets_node).astype(np.int64)
    density = decode_vtk_array(density_node).astype(np.float64)
    if not len(offsets) or not np.all(np.diff(np.r_[0, offsets]) == 4):
        raise ValueError("VTU cells are not four-node quadrilaterals")
    cells = connectivity.reshape(-1, 4)
    if len(cells) != len(offsets) or len(points) != len(density):
        raise ValueError("VTU point/cell array sizes are inconsistent")
    cell_density = density[cells]
    if np.max(np.ptp(cell_density, axis=1)) > 2e-7:
        raise ValueError("expected a cellwise constant physical density field")
    centers = points[cells, :2].mean(axis=1)
    spacings = np.unique(np.round(np.diff(np.unique(centers[:, 0])), 12))
    if not len(spacings):
        raise ValueError("cannot determine the structured VTU grid spacing")
    dx = float(spacings.min())
    nx = int(round((centers[:, 0].max() - centers[:, 0].min()) / dx)) + 1
    ny = int(round((centers[:, 1].max() - centers[:, 1].min()) / dx)) + 1
    result: dict[tuple[int, int], float] = {}
    for center, values in zip(centers, cell_density):
        i = int(round(center[0] / dx - 0.5))
        j = int(round(center[1] / dx - 0.5))
        if (i, j) in result:
            raise ValueError(f"duplicate VTU cell center at ({i},{j})")
        result[(i, j)] = float(values.mean())
    if len(result) != nx * ny:
        raise ValueError("VTU density grid is not a complete rectangle")
    return result


def read_gmsh(path: Path) -> tuple[dict[int, np.ndarray], list[tuple[int, tuple[int, ...]]],
                                    list[tuple[int, tuple[int, ...]]], dict[str, int]]:
    lines = path.read_text(encoding="ascii").splitlines()

    def section(name: str) -> list[str]:
        start = lines.index(f"${name}") + 1
        end = lines.index(f"$End{name}", start)
        return lines[start:end]

    physical = section("PhysicalNames")
    groups = {}
    for line in physical[1:]:
        dimension, identifier, raw_name = line.split(maxsplit=2)
        groups[raw_name.strip('"')] = int(identifier)
    node_lines = section("Nodes")
    nodes = {}
    for line in node_lines[1:]:
        fields = line.split()
        nodes[int(fields[0])] = np.asarray(list(map(float, fields[1:4])))
    quads: list[tuple[int, tuple[int, ...]]] = []
    boundaries: list[tuple[int, tuple[int, ...]]] = []
    element_lines = section("Elements")
    for line in element_lines[1:]:
        fields = list(map(int, line.split()))
        element_type, tag_count = fields[1], fields[2]
        tags = fields[3:3 + tag_count]
        vertex_ids = tuple(fields[3 + tag_count:])
        physical_id = tags[0] if tags else 0
        if element_type == 3:
            if len(vertex_ids) != 4:
                raise ValueError("only linear four-node quads are supported")
            quads.append((physical_id, vertex_ids))
        elif element_type == 1:
            if len(vertex_ids) != 2:
                raise ValueError("only linear boundary segments are supported")
            boundaries.append((physical_id, vertex_ids))
    if not nodes or not quads:
        raise ValueError("Gmsh file contains no nodes or quadrilaterals")
    return nodes, quads, boundaries, groups


def prolong_density(source: dict[tuple[int, int], float], coarse_n: int,
                    centers: np.ndarray) -> np.ndarray:
    values = np.empty(len(centers), dtype=np.float64)
    for index, (x, y) in enumerate(centers):
        coarse_i = min(coarse_n - 1, max(0, int(math.floor(x * coarse_n))))
        coarse_j = min(coarse_n - 1, max(0, int(math.floor(y * coarse_n))))
        values[index] = source[(coarse_i, coarse_j)]
    return values


def q1_shape(r: float, s: float) -> tuple[np.ndarray, np.ndarray]:
    values = np.asarray(((1-r)*(1-s), r*(1-s), r*s, (1-r)*s))
    gradients = np.asarray(((-(1-s), -(1-r)),
                            (1-s, -r), (s, r), (-s, 1-r)))
    return values, gradients


def legendre_gauss(order: int) -> tuple[np.ndarray, np.ndarray]:
    points, weights = np.polynomial.legendre.leggauss(order)
    return 0.5 * (points + 1.0), 0.5 * weights


def solve_reference(case: dict, mesh_path: Path,
                    density_by_coarse_cell: dict[tuple[int, int], float],
                    coarse_n: int, quadrature_orders=(2, 8, 16),
                    include_conductivity_sensitivities: bool = False) -> dict:
    nodes_by_id, quads, boundaries, groups = read_gmsh(mesh_path)
    node_ids = sorted(nodes_by_id)
    index_of = {node_id: index for index, node_id in enumerate(node_ids)}
    coordinates = np.asarray([nodes_by_id[node_id][:2] for node_id in node_ids])
    quad_nodes = np.asarray([[index_of[node_id] for node_id in vertices]
                             for _, vertices in quads], dtype=np.int64)
    centers = coordinates[quad_nodes].mean(axis=1)
    densities = prolong_density(density_by_coarse_cell, coarse_n, centers)
    material = case.get("material", {})
    optimization = case["optimization"]
    void_ratio = float(optimization.get("minimum_conductivity_ratio", 1e-3))
    solid_conductivity = float(material.get("thermal_conductivity", 1.0))
    penalty = float(optimization.get("penalty", 3.0))
    conductivity = void_ratio * solid_conductivity + \
        (solid_conductivity - void_ratio * solid_conductivity) * densities ** penalty

    rows: list[int] = []
    columns: list[int] = []
    entries: list[float] = []
    rhs = np.zeros(len(node_ids), dtype=np.float64)
    cell_unit_stiffness = np.zeros((len(quads), 4, 4), dtype=np.float64)
    r2, w2 = legendre_gauss(2)
    for cell_index, vertices in enumerate(quad_nodes):
        xy = coordinates[vertices]
        k0 = np.zeros((4, 4), dtype=np.float64)
        for sj, s in enumerate(r2):
            for ri, r in enumerate(r2):
                _, grad_ref = q1_shape(r, s)
                jacobian = xy.T @ grad_ref
                det_j = float(np.linalg.det(jacobian))
                if det_j <= 0.0:
                    raise ValueError("quad has a non-positive Jacobian")
                grad = grad_ref @ np.linalg.inv(jacobian)
                k0 += (grad @ grad.T) * det_j * w2[ri] * w2[sj]
        cell_unit_stiffness[cell_index] = k0
        local = conductivity[cell_index] * k0
        rr, cc = np.meshgrid(vertices, vertices, indexing="ij")
        rows.extend(rr.ravel().tolist())
        columns.extend(cc.ravel().tolist())
        entries.extend(local.ravel().tolist())

    flux_map = case["mesh"].get("physical_boundary_fluxes", {})
    dirichlet_group = groups["TopLeftSink"]
    dirichlet_nodes: set[int] = set()
    total_inward_heat = 0.0
    line_points, line_weights = legendre_gauss(2)
    for group, vertex_ids in boundaries:
        a, b = (index_of[vertex_id] for vertex_id in vertex_ids)
        if group == dirichlet_group:
            dirichlet_nodes.update((a, b))
        group_name = next((name for name, identifier in groups.items()
                           if identifier == group), None)
        if group_name not in flux_map:
            continue
        flux = float(flux_map[group_name])
        xa, xb = coordinates[a], coordinates[b]
        length = float(np.linalg.norm(xb - xa))
        total_inward_heat += flux * length
        for t, weight in zip(line_points, line_weights):
            rhs[a] += flux * (1.0 - t) * length * weight
            rhs[b] += flux * t * length * weight

    row_array = np.asarray(rows, dtype=np.int64)
    column_array = np.asarray(columns, dtype=np.int64)
    stiffness = coo_matrix((entries, (row_array, column_array)),
                           shape=(len(node_ids), len(node_ids))).tocsr()
    fixed = np.asarray(sorted(dirichlet_nodes), dtype=np.int64)
    free_mask = np.ones(len(node_ids), dtype=bool)
    free_mask[fixed] = False
    free = np.flatnonzero(free_mask)
    temperature = np.zeros(len(node_ids), dtype=np.float64)
    temperature[free] = spsolve(stiffness[free][:, free], rhs[free])
    residual = stiffness @ temperature - rhs
    relative_free_residual = float(
        np.linalg.norm(residual[free]) / max(1.0, np.linalg.norm(rhs[free])))
    sink_outflow = -float(np.sum(residual[fixed]))
    heat_imbalance = abs(total_inward_heat - sink_outflow) / \
        max(1.0, abs(total_inward_heat))

    constraint = case["constraints"][0]
    region = constraint["region"]
    rho = float(constraint["ks_parameter"])
    lower = np.asarray((region["x_min"], region["y_min"]))
    upper = np.asarray((region["x_max"], region["y_max"]))
    quadrature_results = {}
    q2_basis: list[tuple[np.ndarray, np.ndarray, float, float]] = []
    for order in quadrature_orders:
        gp, gw = legendre_gauss(order)
        samples: list[float] = []
        weights: list[float] = []
        for vertices in quad_nodes:
            xy = coordinates[vertices]
            nodal_temperature = temperature[vertices]
            for si, s in enumerate(gp):
                for ri, r in enumerate(gp):
                    shape, grad_ref = q1_shape(r, s)
                    point = shape @ xy
                    if np.any(point < lower - 1e-12) or np.any(point > upper + 1e-12):
                        continue
                    det_j = float(np.linalg.det(xy.T @ grad_ref))
                    samples.append(float(shape @ nodal_temperature))
                    weights.append(det_j * gw[ri] * gw[si])
                    if order == 2:
                        q2_basis.append((vertices, shape,
                                         float(shape @ nodal_temperature),
                                         float(det_j * gw[ri] * gw[si])))
        if not samples:
            raise ValueError("temperature region has no Gauss samples")
        sample_array = np.asarray(samples)
        weight_array = np.asarray(weights)
        maximum = float(sample_array.max())
        exponential_integral = float(np.sum(
            weight_array * np.exp(rho * (sample_array - maximum))))
        conservative_ks = maximum + math.log(
            exponential_integral / float(weight_array.min())) / rho
        normalized_integral_ks = maximum + math.log(
            exponential_integral / float(weight_array.sum())) / rho
        quadrature_results[str(order)] = {
            "sample_count": len(sample_array),
            "sampled_maximum_temperature": maximum,
            "minimum_jxw": float(weight_array.min()),
            "conservative_ks_maximum_temperature": conservative_ks,
            "normalized_integral_ks_diagnostic_not_an_upper_bound": normalized_integral_ks,
        }
    result = {
        "cells": len(quads),
        "nodes": len(node_ids),
        "density_minimum": float(densities.min()),
        "density_maximum": float(densities.max()),
        "conductivity_minimum": float(conductivity.min()),
        "conductivity_maximum": float(conductivity.max()),
        "total_inward_heat": total_inward_heat,
        "sink_outflow": sink_outflow,
        "relative_heat_imbalance": float(heat_imbalance),
        "relative_free_residual": relative_free_residual,
        "quadrature": quadrature_results,
    }
    if include_conductivity_sensitivities:
        q2_maximum = max(sample[2] for sample in q2_basis)
        exponential_sum = sum(
            weight * math.exp(rho * (temperature_value - q2_maximum))
            for _, _, temperature_value, weight in q2_basis)
        response_rhs = np.zeros(len(node_ids), dtype=np.float64)
        for vertices, shape, temperature_value, weight in q2_basis:
            probability_weight = weight * math.exp(
                rho * (temperature_value - q2_maximum)) / exponential_sum
            response_rhs[vertices] += probability_weight * shape
        adjoint = np.zeros(len(node_ids), dtype=np.float64)
        adjoint[free] = spsolve(stiffness[free][:, free], response_rhs[free])
        result["cell_conductivity_sensitivities"] = [
            -float(adjoint[vertices] @ cell_unit_stiffness[index] @
                   temperature[vertices])
            for index, vertices in enumerate(quad_nodes)
        ]
        result["cell_conductivities"] = conductivity.tolist()
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("mesh", type=Path)
    parser.add_argument("density_vtu", type=Path,
                        help="final density output on the coarse structured grid")
    parser.add_argument("output", type=Path)
    parser.add_argument("--fine-mesh", type=Path)
    parser.add_argument("--coarse-n", type=int, default=32)
    parser.add_argument("--quadrature-orders", type=int, nargs="+", default=[2, 8, 16])
    args = parser.parse_args()
    case = json.loads(args.case.read_text(encoding="utf-8"))
    density = read_vtu_cell_density(args.density_vtu)
    record = {
        "schema_version": 1,
        "reference": "independent_numpy_scipy_sparse_q1_gmsh_heat",
        "numpy_version": np.__version__,
        "scipy_version": scipy.__version__,
        "density_transfer": "piecewise_constant_prolongation_of_frozen_physical_density",
        "mesh": solve_reference(case, args.mesh, density, args.coarse_n,
                                args.quadrature_orders, True),
    }
    if args.fine_mesh:
        record["refined_mesh"] = solve_reference(
            case, args.fine_mesh, density, args.coarse_n,
            args.quadrature_orders, False)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()

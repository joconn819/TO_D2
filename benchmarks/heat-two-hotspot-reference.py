#!/usr/bin/env python3
"""Independent full-density Q1 reference solve for a 2D rectangular heat case.

Usage:
    python3 benchmarks/heat-two-hotspot-reference.py CASE.json OUTPUT.json

The case must describe one uniform-background heat load with zero-temperature
sink patch(es) on x_min and zero or more additive axis-aligned source_regions.
The solve uses NumPy dense linear algebra so it does not depend on deal.II or
SciPy. It assembles bilinear Q1 elements with 2x2 Gauss integration, as in the
repository's deal.II model.

Output JSON schema (schema_version 1):
  mesh_dimensions: [nx, ny] cell counts after uniform refinement
  dofs: scalar Q1 nodal unknown count
  background_heat: integrated uniform source contribution
  source_regions: [{name, integrated_heat}, ...] in case order
  total_generated_heat: sum of background and additive source integrals
  thermal_compliance: assembled load vector dotted with temperature
  maximum_temperature: largest nodal temperature
  sink_heat_rate: total sink reaction, positive for heat leaving the body
  raw_sink_boundary_gradient_rate: direct 2-point integral of the cellwise
      Q1 boundary gradient; diagnostic only, not a conservative flux estimate
  relative_free_residual: free-row residual norm / max(1, full load norm)
  relative_heat_imbalance: |generated heat - sink reaction| / max(1, |source|)

Each sink_regions entry also reports its normalized interval, selected boundary
cell rows, discrete reaction rate, and raw cellwise-gradient integral. The raw
gradient is diagnostic only: it is not equilibrated and does not supply the
conservative total. This is a fixed full-density reference; it does not model
optimized material density.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np


GAUSS = (0.5 * (1.0 - 1.0 / math.sqrt(3.0)),
         0.5 * (1.0 + 1.0 / math.sqrt(3.0)))


def read_case(path: Path) -> dict:
    case = json.loads(path.read_text(encoding="utf-8"))
    if case.get("physics") != "heat" or case.get("dimension") != 2:
        raise ValueError("reference requires a 2D heat case")
    if case.get("response", {}).get("type", "thermal_compliance") != \
            "thermal_compliance":
        raise ValueError("reference supports thermal_compliance only")
    if case.get("load", {}).get("cases"):
        raise ValueError("reference requires one source field, not load.cases")
    mesh = case.get("mesh", {})
    if mesh.get("type", "generated_rectangle") != "generated_rectangle":
        raise ValueError("reference requires a generated_rectangle mesh")
    return case


def sink_intervals(load: dict) -> list[dict]:
    if "sinks" in load:
        sinks = load["sinks"]
    elif "sink" in load:
        sinks = [load["sink"]]
    else:
        raise ValueError("case must define load.sink or load.sinks")
    if not isinstance(sinks, list) or not sinks:
        raise ValueError("sink patches must be a nonempty list")
    intervals = []
    for index, sink in enumerate(sinks):
        center = float(sink["center_y"])
        width = float(sink["width_y"])
        lower, upper = center - 0.5 * width, center + 0.5 * width
        if not (math.isfinite(lower) and math.isfinite(upper) and
                0.0 <= lower < upper <= 1.0):
            raise ValueError(f"sink patch {index} must lie inside normalized [0,1]")
        if intervals and lower < intervals[-1]["upper"]:
            raise ValueError("sink patches must be ordered and disjoint")
        intervals.append({"center_y": center, "width_y": width,
                          "lower": lower, "upper": upper})
    return intervals


def source_regions(load: dict) -> list[dict]:
    regions = load.get("source_regions", [])
    if not isinstance(regions, list):
        raise ValueError("load.source_regions must be an array")
    parsed = []
    names = set()
    for region in regions:
        name = str(region["name"])
        bounds = region["bounds"]
        x_bounds = tuple(map(float, bounds["x"]))
        y_bounds = tuple(map(float, bounds["y"]))
        intensity = float(region.get("intensity", region.get("additional_intensity")))
        if (not name or name in names or len(x_bounds) != 2 or
                len(y_bounds) != 2 or
                not (0.0 <= x_bounds[0] < x_bounds[1] <= 1.0) or
                not (0.0 <= y_bounds[0] < y_bounds[1] <= 1.0) or
                not math.isfinite(intensity) or intensity <= 0.0):
            raise ValueError(f"invalid additive source region {name!r}")
        names.add(name)
        parsed.append({"name": name, "x": x_bounds, "y": y_bounds,
                       "intensity": intensity})
    return parsed


def q1_shape(r: float, s: float):
    values = np.array(((1.0 - r) * (1.0 - s), r * (1.0 - s),
                       (1.0 - r) * s, r * s), dtype=np.float64)
    gradients = np.array(((-(1.0 - s), -(1.0 - r)),
                          (1.0 - s, -r), (-s, 1.0 - r), (s, r)),
                         dtype=np.float64)
    return values, gradients


def selected_sink_rows(interval: dict, ny: int) -> list[int]:
    rows = [j for j in range(ny)
            if interval["lower"] <= (j + 0.5) / ny <= interval["upper"]]
    if not rows:
        rows = [min(ny - 1, int(interval["center_y"] * ny))]
    return rows


def solve(case: dict, density=None, *, sparse=None, include_state=False) -> dict:
    mesh = case["mesh"]
    level = int(mesh.get("refinement_level", 0))
    if level < 0:
        raise ValueError("mesh.refinement_level must be nonnegative")
    factor = 1 << level
    effective = mesh.get("effective_subdivisions")
    if effective is not None:
        nx, ny = map(int, effective[:2])
    else:
        nx, ny = int(mesh["nx"]) * factor, int(mesh["ny"]) * factor
    if nx <= 0 or ny <= 0:
        raise ValueError("mesh subdivisions must be positive")

    dimensions = mesh.get("dimensions", [mesh.get("width", 1.0),
                                          mesh.get("height", 1.0)])
    origin = mesh.get("origin", [0.0, 0.0])
    width, height = map(float, dimensions[:2])
    origin_x, origin_y = map(float, origin[:2])
    conductivity = float(case["material"]["thermal_conductivity"])
    background = float(case["load"]["heat_source"])
    if not all(math.isfinite(v) and v > 0.0
               for v in (width, height, conductivity, background)):
        raise ValueError("width, height, conductivity, and background must be positive")
    hx, hy = width / nx, height / ny
    if density is not None:
        density = np.asarray(density, dtype=np.float64)
        if (density.shape != (ny, nx) or not np.all(np.isfinite(density)) or
                np.any((density < 0) | (density > 1))):
            raise ValueError("density must be a finite [0,1] field on the case grid")
    opt = case.get("optimization", {})
    floor = float(opt.get("minimum_conductivity_ratio", 0.001))
    penalty = float(opt.get("penalty", 3.0))
    if not 0 <= floor <= 1 or not math.isfinite(penalty) or penalty <= 0:
        raise ValueError("invalid SIMP conductivity")
    load = case["load"]
    sinks = sink_intervals(load)
    regions = source_regions(load)

    # Use row-major nodes and the local vertex order (bottom-left,
    # bottom-right, top-left, top-right). The affine rectangle mapping makes
    # the 2x2 Gauss rule exact for the Q1 diffusion integrand.
    node_count = (nx + 1) * (ny + 1)
    # Keep the small dense reference available while bounding memory on larger
    # grids. Sparse assembly uses the same independently integrated elements.
    if sparse is None:
        sparse = node_count > 2500
    if sparse:
        from scipy.sparse import coo_matrix
        entries = np.empty((nx * ny, 16), dtype=np.float64)
        row_indices = np.empty((nx * ny, 16), dtype=np.int64)
        col_indices = np.empty_like(row_indices)
    else:
        stiffness = np.zeros((node_count, node_count), dtype=np.float64)
    load_vector = np.zeros(node_count, dtype=np.float64)
    background_integral = 0.0
    region_integrals = [0.0 for _ in regions]
    quadrature = [(r, s) for s in GAUSS for r in GAUSS]
    jacobian_weight = hx * hy / 4.0

    for j in range(ny):
        for i in range(nx):
            cell_k = conductivity if density is None else conductivity * (
                floor + (1-floor) * density[j, i]**penalty)
            nodes = np.array((j * (nx + 1) + i,
                              j * (nx + 1) + i + 1,
                              (j + 1) * (nx + 1) + i,
                              (j + 1) * (nx + 1) + i + 1), dtype=np.int64)
            element_stiffness = np.zeros((4, 4), dtype=np.float64)
            element_load = np.zeros(4, dtype=np.float64)
            for r, s in quadrature:
                shape, ref_gradients = q1_shape(r, s)
                physical_gradients = ref_gradients * np.array((1.0 / hx, 1.0 / hy))
                x = origin_x + (i + r) * hx
                y = origin_y + (j + s) * hy
                point_x = (x - origin_x) / width
                point_y = (y - origin_y) / height
                source = background
                background_integral += background * jacobian_weight
                for region_index, region in enumerate(regions):
                    if (region["x"][0] <= point_x <= region["x"][1] and
                            region["y"][0] <= point_y <= region["y"][1]):
                        source += region["intensity"]
                        amount = region["intensity"] * jacobian_weight
                        region_integrals[region_index] += amount
                element_stiffness += cell_k * (
                    physical_gradients @ physical_gradients.T) * jacobian_weight
                element_load += shape * source * jacobian_weight
            if sparse:
                cell = j * nx + i
                entries[cell] = element_stiffness.ravel()
                row_indices[cell] = np.repeat(nodes, 4)
                col_indices[cell] = np.tile(nodes, 4)
            else:
                stiffness[np.ix_(nodes, nodes)] += element_stiffness
            load_vector[nodes] += element_load

    if sparse:
        stiffness = coo_matrix((entries.ravel(), (row_indices.ravel(), col_indices.ravel())),
                               shape=(node_count, node_count)).tocsr()

    # Positive prescribed flux enters the domain. Each Q1 edge has two
    # endpoint shape functions whose integrals are half the edge length.
    boundary_flux_integral = 0.0
    for face, flux in load.get("boundary_fluxes", {}).items():
        if face == "x_max":
            edges = [(j * (nx + 1) + nx, (j + 1) * (nx + 1) + nx)
                     for j in range(ny)]
            edge_length = hy
        elif face in ("y_min", "y_max"):
            row = 0 if face == "y_min" else ny
            edges = [(row * (nx + 1) + i, row * (nx + 1) + i + 1)
                     for i in range(nx)]
            edge_length = hx
        else:
            raise ValueError(f"unsupported boundary flux face {face!r}")
        for endpoints in edges:
            load_vector[list(endpoints)] += float(flux) * edge_length / 2
            boundary_flux_integral += float(flux) * edge_length

    sink_rows = [selected_sink_rows(sink, ny) for sink in sinks]
    sink_nodes = []
    boundary_union = set()
    for patch_index, rows in enumerate(sink_rows):
        patch_nodes = set()
        for row in rows:
            patch_nodes.add(row * (nx + 1))
            patch_nodes.add((row + 1) * (nx + 1))
        if boundary_union.intersection(patch_nodes):
            raise ValueError("sink patches share boundary DoFs; per-patch reaction split is ambiguous")
        boundary_union.update(patch_nodes)
        sink_nodes.append(patch_nodes)
    constrained = np.array(sorted(boundary_union), dtype=np.int64)
    free_mask = np.ones(node_count, dtype=bool)
    free_mask[constrained] = False
    free = np.flatnonzero(free_mask)
    temperature = np.zeros(node_count, dtype=np.float64)
    if sparse:
        from scipy.sparse.linalg import spsolve
        temperature[free] = spsolve(stiffness[free][:, free], load_vector[free])
    else:
        temperature[free] = np.linalg.solve(
            stiffness[np.ix_(free, free)], load_vector[free])

    residual = stiffness @ temperature - load_vector
    sink_reaction = -float(np.sum(residual[constrained]))
    patch_reactions = [-float(np.sum(residual[np.fromiter(sorted(nodes),
                                                            dtype=np.int64)]))
                       for nodes in sink_nodes]

    # Independently integrate -k grad(T).n over each selected x_min sink face
    # with the same two-point Gauss rule. This raw cellwise Q1 gradient is not
    # equilibrated and can be nonconservative on coarse meshes; the discrete
    # weak-form reaction remains the heat-balance quantity.
    patch_fluxes = [0.0 for _ in sinks]
    outward_normal_x = -1.0
    for patch_index, rows in enumerate(sink_rows):
        for row in rows:
            cell_k = conductivity if density is None else conductivity * (
                floor + (1-floor) * density[row, 0]**penalty)
            element_nodes = np.array((row * (nx + 1), row * (nx + 1) + 1,
                                      (row + 1) * (nx + 1),
                                      (row + 1) * (nx + 1) + 1), dtype=np.int64)
            local_temperature = temperature[element_nodes]
            for s in GAUSS:
                _, ref_gradients = q1_shape(0.0, s)
                physical_gradients = ref_gradients * np.array((1.0 / hx, 1.0 / hy))
                gradient_x = float(local_temperature @ physical_gradients[:, 0])
                outward_flux = -cell_k * gradient_x * outward_normal_x
                patch_fluxes[patch_index] += outward_flux * hy / 2.0

    total_generated_heat = (background_integral + sum(region_integrals) +
                            boundary_flux_integral)
    free_residual = float(np.linalg.norm(residual[free]))
    relative_free_residual = free_residual / max(
        1.0, float(np.linalg.norm(load_vector)))
    relative_heat_imbalance = abs(total_generated_heat - sink_reaction) / max(
        1.0, abs(total_generated_heat))
    sink_flux_total = sum(patch_fluxes)
    output = {
        "schema_version": 1,
        "reference": "independent_numpy_full_density_q1_heat_2d",
        "mesh_dimensions": [nx, ny],
        "dofs": node_count,
        "physical_dimensions": [width, height],
        "origin": [origin_x, origin_y],
        "thermal_conductivity": conductivity,
        "background_heat": background_integral,
        "prescribed_boundary_heat": boundary_flux_integral,
        "source_regions": [
            {"name": region["name"], "integrated_heat": amount}
            for region, amount in zip(regions, region_integrals)
        ],
        "total_generated_heat": total_generated_heat,
        "thermal_compliance": float(load_vector @ temperature),
        "maximum_temperature": float(np.max(temperature)),
        "sink_heat_rate": sink_reaction,
        "sink_heat_rates": patch_reactions,
        "raw_sink_boundary_gradient_rate": sink_flux_total,
        "raw_sink_boundary_gradient_rates": patch_fluxes,
        "reaction_raw_gradient_relative_difference": abs(
            sink_flux_total - sink_reaction) / max(1.0, abs(sink_reaction)),
        "relative_free_residual": relative_free_residual,
        "relative_heat_imbalance": relative_heat_imbalance,
        "sink_regions": [
            {"center_y": sink["center_y"], "width_y": sink["width_y"],
             "selected_cell_rows": rows,
             "discrete_reaction_rate": reaction,
             "raw_boundary_gradient_rate": flux}
            for sink, rows, reaction, flux in zip(
                sinks, sink_rows, patch_reactions, patch_fluxes)
        ],
    }
    # Temperature response regions use the same quadrature-point inclusion
    # convention as the native model. Bounds are normalized to the domain.
    responses = []
    for constraint in case.get("constraints", []):
        if constraint.get("type") != "mean_temperature":
            continue
        region = constraint["region"]
        integral = volume = 0.0
        for j in range(ny):
            for i in range(nx):
                nodes = (j * (nx + 1) + i, j * (nx + 1) + i + 1,
                         (j + 1) * (nx + 1) + i, (j + 1) * (nx + 1) + i + 1)
                for r, s in quadrature:
                    x, y = (i + r) / nx, (j + s) / ny
                    if (region["x_min"] <= x <= region["x_max"] and
                            region["y_min"] <= y <= region["y_max"]):
                        shape, _ = q1_shape(r, s)
                        integral += float(shape @ temperature[list(nodes)]) * jacobian_weight
                        volume += jacobian_weight
        if volume <= 0:
            raise ValueError("temperature response region contains no quadrature points")
        mean = integral / volume
        responses.append({"name": region["name"], "mean_temperature": mean,
                          "normalized_residual": (mean - constraint["upper_bound"]) /
                          constraint["scale"]})
    if responses:
        output["mean_temperature_constraints"] = responses
    if include_state:
        output["temperature"] = temperature.reshape(ny + 1, nx + 1)
    return output


def main(argv: list[str]) -> int:
    if len(argv) != 3:
        print(__doc__.split("\n\n")[0], file=sys.stderr)
        print("usage: heat-two-hotspot-reference.py CASE.json OUTPUT.json",
              file=sys.stderr)
        return 2
    case_path, output_path = map(Path, argv[1:])
    result = solve(read_case(case_path))
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n",
                           encoding="utf-8")
    print(f"Independent Q1 heat reference written to {output_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))

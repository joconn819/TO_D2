#!/usr/bin/env python3
"""Prolong an active nested cut-heat design onto a finer sampled grid."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path


def _load_case(path):
    case_path = Path(path).resolve()
    case = json.loads(case_path.read_text(encoding="utf-8"))
    if (case.get("run_mode") != "nested_density_optimization" or
            case.get("benchmark") != "implicit_heat_nested_optimization" or
            case.get("physics") != "heat" or
            case.get("dimension") != 2):
        raise ValueError(f"{case_path} is not a nested cut-heat case")
    mesh = case["mesh"]
    if mesh.get("type") != "sampled_level_set":
        raise ValueError(f"{case_path} must use a sampled level-set mesh")
    source = (case_path.parent / mesh["samples_file"]).resolve()
    rows = [[float(value) for value in row]
            for row in csv.reader(source.read_text(encoding="utf-8").splitlines())]
    if (len(rows) != mesh["ny"] or
            any(len(row) != mesh["nx"] for row in rows) or
            any(not math.isfinite(value) for row in rows for value in row)):
        raise ValueError(f"invalid sampled level-set grid in {source}")
    return case_path, case, source, rows


def _load_design(path, minimum_density):
    values_by_background = {}
    with Path(path).open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        expected = ["active_index", "background_cell", "inside_area",
                    "design_density"]
        if reader.fieldnames != expected:
            raise ValueError(
                "design CSV must include active_index, background_cell, "
                "inside_area, and design_density columns")
        for expected_index, row in enumerate(reader):
            active_index = int(row["active_index"])
            background_cell = int(row["background_cell"])
            inside_area = float(row["inside_area"])
            value = float(row["design_density"])
            if (active_index != expected_index or background_cell < 0 or
                    background_cell in values_by_background or
                    not math.isfinite(inside_area) or inside_area <= 0.0 or
                    not math.isfinite(value) or
                    not minimum_density <= value <= 1.0):
                raise ValueError("design CSV contains malformed active-cell data")
            values_by_background[background_cell] = value
    if not values_by_background:
        raise ValueError("design CSV contains no active cells")
    return values_by_background


def _sample_bilinear(grid, x, y):
    ix = min(int(math.floor(x)), len(grid[0]) - 2)
    iy = min(int(math.floor(y)), len(grid) - 2)
    tx = x - ix
    ty = y - iy
    return ((1.0 - ty) * ((1.0 - tx) * grid[iy][ix] + tx * grid[iy][ix + 1]) +
            ty * ((1.0 - tx) * grid[iy + 1][ix] +
                  tx * grid[iy + 1][ix + 1]))


def transfer(coarse_case_path, design_path, fine_case_path, output_path, factor):
    coarse_path, coarse, _, coarse_level_set = _load_case(coarse_case_path)
    fine_path, fine, fine_samples_path, fine_level_set = _load_case(fine_case_path)
    if type(factor) is not int or factor < 2:
        raise ValueError("factor must be an integer of at least 2")
    coarse_mesh = coarse["mesh"]
    fine_mesh = fine["mesh"]
    if (coarse_mesh["bounds"] != fine_mesh["bounds"] or
            fine_mesh["nx"] - 1 != factor * (coarse_mesh["nx"] - 1) or
            fine_mesh["ny"] - 1 != factor * (coarse_mesh["ny"] - 1)):
        raise ValueError("fine case must be a uniformly nested refinement of coarse case")
    coarse_opt = coarse["optimization"]
    fine_opt = fine["optimization"]
    for key in ("minimum_density", "volume_fraction", "filter_radius"):
        if coarse_opt[key] != fine_opt[key]:
            raise ValueError(f"coarse and fine cases must have the same {key}")
    for key in ("minimum_conductivity_ratio", "penalty"):
        if coarse_opt.get(key) != fine_opt.get(key):
            raise ValueError(f"coarse and fine cases must have the same {key}")
    coarse_reference = coarse["implicit_heat_reference"]
    fine_reference = fine["implicit_heat_reference"]
    for key in ("density", "minimum_density", "minimum_conductivity_ratio",
                "simp_exponent", "source", "nitsche_penalty",
                "ghost_penalty", "preconditioner", "ssor_omega",
                "chebyshev_degree"):
        if coarse_reference.get(key) != fine_reference.get(key):
            raise ValueError(f"coarse and fine cases must have the same {key}")

    coarse_cells_x = coarse_mesh["nx"] - 1
    coarse_cells_y = coarse_mesh["ny"] - 1
    fine_cells_x = fine_mesh["nx"] - 1
    fine_cells_y = fine_mesh["ny"] - 1
    scale = max(1.0, *(abs(value) for row in coarse_level_set for value in row))
    tolerance = 5e-13 * scale
    for j, row in enumerate(fine_level_set):
        for i, value in enumerate(row):
            expected = _sample_bilinear(
                coarse_level_set, i / factor, j / factor)
            if abs(value - expected) > tolerance:
                raise ValueError(
                    "fine sampled level set is not a bilinear refinement of the coarse grid")

    coarse_design = _load_design(design_path, coarse_opt["minimum_density"])
    min_density = fine_opt["minimum_density"]
    background_values = [min_density] * (fine_cells_x * fine_cells_y)
    for j in range(fine_cells_y):
        for i in range(fine_cells_x):
            coarse_i = i // factor
            coarse_j = j // factor
            coarse_background = coarse_j * coarse_cells_x + coarse_i
            fine_background = j * fine_cells_x + i
            corners = (fine_level_set[j][i], fine_level_set[j][i + 1],
                       fine_level_set[j + 1][i + 1],
                       fine_level_set[j + 1][i])
            corner_scale = max(1.0, *(abs(value) for value in corners))
            corner_tolerance = 32.0 * 2.220446049250313e-16 * corner_scale
            could_be_active = not all(value > corner_tolerance for value in corners)
            parent_value = coarse_design.get(coarse_background)
            if could_be_active and parent_value is None:
                raise ValueError(
                    "a potentially active fine cell has no active coarse parent")
            if parent_value is not None:
                background_values[fine_background] = parent_value

    payload = {
        "schema_version": 1,
        "cell_order": "background_cells_row_major_yx",
        "grid_nodes": [fine_mesh["nx"], fine_mesh["ny"]],
        "bounds": fine_mesh["bounds"],
        "level_set_sha256": hashlib.sha256(
            fine_samples_path.read_bytes()).hexdigest(),
        "values": background_values,
    }
    target = Path(output_path)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(payload, separators=(",", ":")) + "\n",
                      encoding="utf-8")
    return len(coarse_design), len(background_values)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coarse_case")
    parser.add_argument("coarse_design_csv")
    parser.add_argument("fine_case")
    parser.add_argument("output_json")
    parser.add_argument("--factor", type=int, required=True)
    args = parser.parse_args()
    try:
        coarse_cells, fine_background_cells = transfer(
            args.coarse_case, args.coarse_design_csv, args.fine_case,
            args.output_json, args.factor)
    except (OSError, ValueError, KeyError, TypeError, json.JSONDecodeError) as error:
        parser.error(str(error))
    print(json.dumps({
        "coarse_active_design_cells": coarse_cells,
        "fine_background_cells": fine_background_cells,
        "initial_design_file": str(Path(args.output_json)),
    }, indent=2))


if __name__ == "__main__":
    main()

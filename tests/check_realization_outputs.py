#!/usr/bin/env python3
"""Validate the Stage 1 density-to-solid acceptance artifacts."""

import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
sys.path.insert(0, str(ROOT / "realization"))

from case_config import load_case  # noqa: E402
from density_input import read_vtu_density, threshold_mask  # noqa: E402
from extrude import read_ascii_stl, validate_closed_surface  # noqa: E402
from record import read_realization_record  # noqa: E402


def _require(condition, message):
    if not condition:
        raise AssertionError(message)


def _line_signed_area(coordinates):
    return 0.5 * sum(
        x0 * y1 - x1 * y0
        for (x0, y0), (x1, y1) in zip(coordinates, coordinates[1:])
    )


def validate_realization_outputs(prefix, case_path):
    """Check optimization feasibility, exported loops, STL shell, and record."""
    prefix = Path(prefix)
    case = load_case(case_path)
    realization = case["realization"]
    _require(realization["enabled"], "case must enable realization")
    resolved_path = Path(str(prefix) + ".resolved.json")
    density_path = Path(str(prefix) + ".vtu")
    history_path = Path(str(prefix) + ".csv")
    profile_path = Path(str(prefix) + ".profile.json")
    stl_path = Path(str(prefix) + ".stl")
    record_path = Path(str(prefix) + ".realization.json")
    reanalysis_path = Path(str(prefix) + ".reanalysis.json")
    for path in (resolved_path, density_path, history_path, profile_path,
                 stl_path, record_path, reanalysis_path):
        _require(path.is_file(), f"missing realization acceptance artifact: {path}")

    resolved = json.loads(resolved_path.read_text(encoding="utf-8"))
    _require(resolved.get("name") == case["name"], "resolved case name changed")
    _require(resolved.get("mesh") == case["mesh"], "resolved mesh changed")
    _require(resolved.get("realization") == realization,
             "resolved realization settings changed")

    grid = read_vtu_density(density_path)
    _require((grid.nx, grid.ny) == (case["mesh"]["nx"], case["mesh"]["ny"]),
             "VTU density mesh does not match the case")
    initial_cell_count = sum(sum(row) for row in threshold_mask(
        grid, realization["threshold"]
    ))

    with history_path.open(newline="", encoding="utf-8") as stream:
        history = list(csv.DictReader(stream))
    _require(len(history) >= 2, "optimization history needs initial and final rows")
    try:
        initial_compliance = float(history[0]["compliance"])
        final_compliance = float(history[-1]["compliance"])
        final_volume = float(history[-1]["volume_fraction"])
    except (KeyError, ValueError) as error:
        raise AssertionError("optimization history is missing finite compliance/volume") from error
    _require(all(math.isfinite(value) for value in
                 (initial_compliance, final_compliance, final_volume)),
             "optimization history contains a non-finite value")
    _require(initial_compliance > 0.0 and final_compliance > 0.0,
             "density-model compliance values must be positive")
    _require(final_compliance < initial_compliance,
             "optimization did not achieve lower compliance than its initial design")
    _require(abs(final_volume - case["optimization"]["volume_fraction"]) <= 0.001,
             "final design violates the volume-fraction tolerance")

    profile = json.loads(profile_path.read_text(encoding="utf-8"))
    _require(profile.get("format") == "TO_D2_PLANAR_PROFILE" and
             profile.get("coordinate_frame") == "local_cartesian",
             "profile must declare TO_D2 local Cartesian coordinates")
    _require(profile.get("units") == realization["units"], "profile units do not match case")
    loops = profile.get("loops")
    _require(isinstance(loops, list) and bool(loops), "profile must contain closed loops")
    profile_area = 0.0
    for feature in loops:
        coordinates = feature.get("points", [])
        _require(len(coordinates) >= 4 and coordinates[0] == coordinates[-1],
                 "profile contains an open boundary loop")
        signed_area = _line_signed_area(coordinates)
        _require(math.isclose(signed_area, feature.get("signed_area", math.nan),
                              rel_tol=1e-10, abs_tol=1e-12),
                 "profile loop area does not match its metadata")
        _require(feature.get("is_hole") == (signed_area < 0.0),
                 "profile loop orientation does not match hole metadata")
        profile_area += signed_area
    mask = profile.get("mask")
    _require(isinstance(mask, list) and len(mask) == grid.ny and
             all(isinstance(row, list) and len(row) == grid.nx for row in mask),
             "profile must preserve the realized cell mask")
    _require(all(type(value) is int and value in (0, 1)
                 for row in mask for value in row),
             "profile mask must contain only binary cells")
    realized_cells = sum(sum(row) for row in mask)
    occupied = {
        (x, y)
        for y, row in enumerate(mask)
        for x, retained in enumerate(row)
        if retained
    }
    connected = set()
    pending = [next(iter(occupied))] if occupied else []
    while pending:
        x, y = pending.pop()
        if (x, y) in connected:
            continue
        connected.add((x, y))
        pending.extend((x + dx, y + dy) for dx, dy in
                       ((-1, 0), (1, 0), (0, -1), (0, 1))
                       if (x + dx, y + dy) in occupied and
                       (x + dx, y + dy) not in connected)
    _require(connected == occupied,
             "realized mask must be a single edge-connected component")

    expected_attachments = {}
    for item in realization["attachments"]:
        cells = []
        for position in range(item["start"], item["end"] + 1):
            if item["side"] == "left":
                cells.append((0, position))
            elif item["side"] == "right":
                cells.append((grid.nx - 1, position))
            elif item["side"] == "bottom":
                cells.append((position, 0))
            else:
                cells.append((position, grid.ny - 1))
        expected_attachments[item["name"]] = (
            item["kind"], item["side"], set(cells)
        )
    profile_attachments = profile.get("attachments")
    _require(isinstance(profile_attachments, list),
             "profile must contain attachment cells")
    observed_attachment_names = set()
    attachment_kinds = set()
    for item in profile_attachments:
        _require(isinstance(item, dict) and item.get("name") in expected_attachments,
                 "profile attachment cells must match named case attachments")
        name = item["name"]
        _require(name not in observed_attachment_names,
                 "profile attachment cells contain duplicate tags")
        observed_attachment_names.add(name)
        expected_kind, expected_side, expected_cells = expected_attachments[name]
        cells = item.get("cells")
        _require(item.get("kind") == expected_kind and
                 item.get("side") == expected_side and isinstance(cells, list),
                 "profile attachment cells differ from case boundary tags")
        actual_cells = set()
        for cell in cells:
            _require(isinstance(cell, list) and len(cell) == 2 and
                     all(type(index) is int for index in cell),
                     "profile attachment cells must be integer grid coordinates")
            x, y = cell
            _require((x, y) in occupied,
                     "profile attachment cells must be retained in the realized mask")
            actual_cells.add((x, y))
        _require(actual_cells == expected_cells,
                 "profile attachment cells differ from the case boundary segments")
        attachment_kinds.add(expected_kind)
    _require(observed_attachment_names == set(expected_attachments) and
             attachment_kinds == {"support", "load"},
             "profile attachment cells must preserve support and load strips")

    record = read_realization_record(record_path)
    _require(record["source_run_id"] == case["name"], "record source run ID differs")
    _require(record["units"] == realization["units"], "record units differ from case")
    _require(record["threshold"] == realization["threshold"], "record threshold differs")
    _require(record["mesh"]["dimensions"] == [grid.nx, grid.ny],
             "record mesh cell counts differ")
    for actual, expected in zip(record["mesh"]["spacing"], grid.spacing):
        _require(math.isclose(actual, expected, rel_tol=1e-10, abs_tol=1e-12),
                 "record mesh spacing differs from VTU")
    expected_supports = sorted(item["name"] for item in realization["attachments"]
                               if item["kind"] == "support")
    expected_loads = sorted(item["name"] for item in realization["attachments"]
                            if item["kind"] == "load")
    _require(sorted(record["boundary_tags"]["supports"]) == expected_supports,
             "record support tags differ from case")
    _require(sorted(record["boundary_tags"]["loads"]) == expected_loads,
             "record load tags differ from case")
    geometry = record["geometry"]
    _require(geometry["extrusion_thickness"] == realization["extrusion_thickness"],
             "record extrusion thickness differs from case")
    _require(math.isclose(profile_area, geometry["area"],
                          rel_tol=1e-10, abs_tol=1e-12),
             "GeoJSON profile area differs from realization record")

    surface = read_ascii_stl(stl_path)
    stl_volume = validate_closed_surface(surface)
    expected_volume = geometry["area"] * geometry["extrusion_thickness"]
    volume_relative_error = abs(stl_volume - expected_volume) / expected_volume
    _require(volume_relative_error <= 0.001,
             "STL volume does not match profile area times extrusion thickness")
    metrics = record["validation"]
    _require(metrics["watertight"] and metrics["consistently_oriented"] and
             metrics["positive_volume"], "record does not certify a valid solid")
    _require(metrics["triangle_count"] == len(surface.triangles),
             "record triangle count differs from STL")
    _require(metrics["retained_density_cells"] == initial_cell_count,
             "record thresholded-cell count differs from density VTU")

    reanalysis = json.loads(reanalysis_path.read_text(encoding="utf-8"))
    _require(reanalysis.get("schema_version") == 1 and
             reanalysis.get("analysis") == "solid_only_elasticity" and
             reanalysis.get("material_model") == "plane_strain",
             "solid reanalysis result schema or material model differs")
    _require(reanalysis.get("retained_cells") == realized_cells,
             "solid reanalysis cell count differs from the realized mask")
    reanalysis_values = (
        reanalysis.get("compliance"),
        reanalysis.get("maximum_displacement"),
        reanalysis.get("relative_free_residual"),
        reanalysis.get("relative_vertical_force_imbalance"),
    )
    _require(all(isinstance(value, (int, float)) and math.isfinite(value)
                 for value in reanalysis_values),
             "solid reanalysis contains non-finite results")
    compliance, maximum_displacement, free_residual, force_imbalance = reanalysis_values
    _require(compliance > 0.0 and maximum_displacement > 0.0,
             "solid reanalysis responses must be positive")
    _require(free_residual <= 1e-8,
             "solid reanalysis free residual exceeds 1e-8")
    _require(force_imbalance <= 1e-6,
             "solid reanalysis force balance exceeds 1e-6")
    attachment_added_area = metrics.get("attachment_added_area")
    _require(isinstance(attachment_added_area, (int, float)) and
             math.isfinite(attachment_added_area) and attachment_added_area >= 0.0,
             "realization record must report non-negative attachment area")
    threshold_area = initial_cell_count * grid.spacing[0] * grid.spacing[1]
    cell_area = grid.spacing[0] * grid.spacing[1]
    expected_added_cells = realized_cells - initial_cell_count
    _require(expected_added_cells >= 0 and math.isclose(
        attachment_added_area, expected_added_cells * cell_area,
        rel_tol=1e-10, abs_tol=1e-12,
    ), "attachment area must match cells added to the retained mask")
    _require(math.isclose(
        geometry["area"], realized_cells * cell_area,
        rel_tol=1e-10, abs_tol=1e-12,
    ) and math.isclose(
        geometry["area"], threshold_area + attachment_added_area,
        rel_tol=1e-10, abs_tol=1e-12,
    ), "realized area must match mask cells and attachment area")

    domain_area = case["mesh"]["width"] * case["mesh"]["height"]
    area_fraction = geometry["area"] / domain_area
    _require(abs(area_fraction - case["optimization"]["volume_fraction"]) <= 0.02,
             "realized area fraction is outside the target tolerance")

    # The saved-field CLI must reproduce the exact same realization as the
    # integrated optimization run. This exercises the real MVP settings and
    # VTU artifact for both CPU and CUDA acceptance runs without repeating the
    # optimization or solid reanalysis.
    with tempfile.TemporaryDirectory(prefix="topd2-mvp-replay-") as directory:
        replay_directory = Path(directory)
        replay = subprocess.run(
            [sys.executable, str(ROOT / "tools" / "topd2.py"), "realize",
             str(case_path), "--density-field", str(density_path),
             "--output-dir", str(replay_directory)],
            capture_output=True, text=True, check=False,
        )
        _require(replay.returncode == 0,
                 f"MVP realization replay failed: {replay.stderr.strip()}")
        replay_prefix = replay_directory / case["name"]
        for suffix in (".profile.json", ".stl", ".realization.json"):
            original = Path(str(prefix) + suffix)
            regenerated = Path(str(replay_prefix) + suffix)
            _require(regenerated.is_file(),
                     f"MVP replay did not write {regenerated.name}")
            _require(original.read_bytes() == regenerated.read_bytes(),
                     f"MVP replay changed {suffix} artifacts")

    return {
        "initial_compliance": initial_compliance,
        "final_compliance": final_compliance,
        "final_volume_fraction": final_volume,
        "realized_area_fraction": area_fraction,
        "retained_cells": initial_cell_count,
        "triangle_count": len(surface.triangles),
        "stl_volume": stl_volume,
        "volume_relative_error": volume_relative_error,
        "solid_compliance": compliance,
        "density_compliance": final_compliance,
        "relative_compliance_change":
            (compliance - final_compliance) / final_compliance,
        "maximum_displacement": maximum_displacement,
        "solid_free_residual": free_residual,
        "force_imbalance": force_imbalance,
        "attachment_added_area": attachment_added_area,
        "thresholded_area": threshold_area,
        "saved_field_replay_identical": True,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("prefix", type=Path)
    parser.add_argument("case", type=Path)
    args = parser.parse_args()
    result = validate_realization_outputs(args.prefix, args.case)
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()

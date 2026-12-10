#!/usr/bin/env python3
"""Compare the full-density two-hotspot case with an independent Q1 reference."""
import json
import math
import sys
from pathlib import Path


def close(actual, expected, *, rel=1e-9, absolute=1e-11):
    return math.isclose(float(actual), float(expected), rel_tol=rel,
                        abs_tol=absolute)


def load(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


if len(sys.argv) != 4:
    raise SystemExit(
        "usage: check_heat_two_hotspots_reference.py CASE_JSON REFERENCE_JSON OUTPUT_PREFIX"
    )

case_path, reference_path, prefix_arg = sys.argv[1:]
case = load(case_path)
reference = load(reference_path)
prefix = Path(prefix_arg)
resolved = load(str(prefix) + ".resolved.json")
optimization = load(str(prefix) + ".optimization.json")
profile = load(str(prefix) + ".profile.json")
realization = load(str(prefix) + ".realization.json")
reanalysis = load(str(prefix) + ".reanalysis.json")

mesh = case["mesh"]
nx, ny = int(mesh["nx"]), int(mesh["ny"])
load_case = case["load"]
assert case["physics"] == resolved["physics"] == "heat"
assert case["dimension"] == resolved["dimension"] == 2
assert resolved["mesh"]["nx"] == nx and resolved["mesh"]["ny"] == ny
assert reference["mesh_dimensions"] == [nx, ny]
assert resolved["material"]["thermal_conductivity"] == \
    case["material"]["thermal_conductivity"]

# Require the resolved case to preserve the exact prescribed background source,
# sink interval, and named additive hot-spot regions.
for key in ("heat_source", "sink", "source_regions"):
    assert resolved["load"][key] == load_case[key], (
        key, resolved["load"][key], load_case[key])
assert reference["background_heat"] > 0.0
assert close(reference["background_heat"],
             load_case["heat_source"] * mesh["width"] * mesh["height"])
regions = reference["source_regions"]
expected_regions = load_case["source_regions"]
assert [region["name"] for region in regions] == [
    region["name"] for region in expected_regions]
for measured, prescribed in zip(regions, expected_regions):
    area_fraction = math.prod(
        bounds[1] - bounds[0]
        for bounds in prescribed["bounds"].values())
    expected_integral = (
        prescribed["intensity"] * area_fraction * mesh["width"] * mesh["height"])
    assert close(measured["integrated_heat"], expected_integral), (
        measured, expected_integral)
assert close(reference["total_generated_heat"],
             reference["background_heat"] +
             sum(region["integrated_heat"] for region in regions))
assert reference["thermal_compliance"] > 0.0
assert reference["maximum_temperature"] > 0.0
assert reference["relative_free_residual"] <= 1e-9
assert reference["relative_heat_imbalance"] <= 1e-9
assert close(reference["total_generated_heat"], reference["sink_heat_rate"],
             rel=1e-9, absolute=1e-10)
sink_inputs = (load_case["sinks"] if "sinks" in load_case
               else [load_case["sink"]])
assert len(reference["sink_heat_rates"]) == len(sink_inputs)
assert len(reference["sink_regions"]) == len(sink_inputs)
assert math.isfinite(float(reference["raw_sink_boundary_gradient_rate"]))
assert math.isfinite(float(reference["reaction_raw_gradient_relative_difference"]))

# This fixture is intentionally a full-density state, so the optimized solve,
# realized mask, and solid-only reanalysis all represent the same Q1 problem.
assert case["optimization"]["volume_fraction"] == 1.0
assert close(resolved["optimization"]["volume_fraction"], 1.0)
assert close(optimization["volume_fraction"], 1.0)
assert close(optimization["initial_objective"], reference["thermal_compliance"])
assert close(optimization["final_objective"], reference["thermal_compliance"])
mask = profile["mask"]
assert profile["mesh_dimensions"] == [nx, ny]
assert len(mask) == ny and all(len(row) == nx for row in mask)
assert all(bool(value) for row in mask for value in row), (
    "full-density reference realization must retain every cell")
assert reanalysis["analysis"] == "solid_only_heat_2d"
assert reanalysis["retained_cells"] == nx * ny
assert realization["geometry"]["retained_cell_count"] == nx * ny
assert realization["validation"]["watertight"]
assert realization["validation"]["boundary_loop_count"] == 1
assert close(reanalysis["thermal_compliance"], reference["thermal_compliance"])
assert close(reanalysis["maximum_temperature"], reference["maximum_temperature"])
assert close(reanalysis["generated_heat"], reference["total_generated_heat"])
assert close(reanalysis["sink_heat_rate"], reference["sink_heat_rate"])
assert len(reanalysis["sink_heat_rates"]) == 1
assert close(reanalysis["sink_heat_rates"][0], reference["sink_heat_rates"][0])
assert reanalysis["relative_free_residual"] <= 1e-9
assert reanalysis["relative_heat_imbalance"] <= 1e-9

print("full-density two-hotspot Q1 response, source integration, realization, and heat balance match the independent reference")

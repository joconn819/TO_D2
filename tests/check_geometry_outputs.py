#!/usr/bin/env python3
"""Check physical geometry propagation through 2D realization and reanalysis."""

import json
import math
import csv
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))

from density_input import read_vtu_density  # noqa: E402


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def close_sequence(actual, expected, message, *, rel_tol=1e-10, abs_tol=1e-12):
    require(len(actual) == len(expected), message)
    require(all(math.isclose(float(a), float(e), rel_tol=rel_tol, abs_tol=abs_tol)
                for a, e in zip(actual, expected)), message)


def check(prefix, case_path):
    prefix = Path(prefix)
    case = json.loads(Path(case_path).read_text(encoding="utf-8"))
    mesh = case["mesh"]
    origin = mesh["origin"]
    extents = [mesh["width"], mesh["height"]]
    spacing = [extents[0] / mesh["nx"], extents[1] / mesh["ny"]]

    resolved_path = Path(str(prefix) + ".resolved.json")
    optimization_path = Path(str(prefix) + ".optimization.json")
    history_path = Path(str(prefix) + ".csv")
    vtu_path = Path(str(prefix) + ".vtu")
    profile_path = Path(str(prefix) + ".profile.json")
    record_path = Path(str(prefix) + ".realization.json")
    stl_path = Path(str(prefix) + ".stl")
    reanalysis_path = Path(str(prefix) + ".reanalysis.json")
    for artifact in (resolved_path, optimization_path, history_path,
                     vtu_path, profile_path, record_path,
                     stl_path, reanalysis_path):
        require(artifact.is_file(), f"missing geometry integration artifact: {artifact}")

    resolved = json.loads(resolved_path.read_text(encoding="utf-8"))
    resolved_mesh = resolved["mesh"]
    close_sequence(resolved_mesh["origin"], origin,
                   "resolved mesh origin differs from input")
    close_sequence([resolved_mesh["width"], resolved_mesh["height"]], extents,
                   "resolved mesh extents differ from input")

    optimization = json.loads(optimization_path.read_text(encoding="utf-8"))
    target_volume = case["optimization"]["volume_fraction"]
    require(math.isclose(optimization["volume_fraction"], target_volume,
                         rel_tol=1e-9, abs_tol=1e-10),
            "optimization summary volume fraction differs from target")
    with history_path.open(newline="", encoding="utf-8") as stream:
        history = list(csv.DictReader(stream))
    require(bool(history) and math.isclose(
        float(history[-1]["volume_fraction"]), target_volume,
        rel_tol=1e-9, abs_tol=1e-10),
        "final reported volume fraction differs from target")

    grid = read_vtu_density(vtu_path)
    require((grid.nx, grid.ny) == (mesh["nx"], mesh["ny"]),
            "density VTU cell counts differ from input")
    # deal.II writes physical point coordinates as Float32, so compare the VTU
    # geometry at its storage precision; JSON realization metadata stays double.
    close_sequence(grid.origin, origin, "density VTU origin differs from input",
                   rel_tol=1e-6, abs_tol=1e-7)
    close_sequence(grid.spacing, spacing, "density VTU spacing differs from input",
                   rel_tol=1e-6, abs_tol=1e-7)
    close_sequence(grid.dimensions, extents,
                   "density VTU physical extents differ from input",
                   rel_tol=1e-6, abs_tol=1e-7)

    profile = json.loads(profile_path.read_text(encoding="utf-8"))
    expected_format = ("TO_D2_MBB_PLANAR_PROFILE" if case["benchmark"] == "mbb_half"
                       else "TO_D2_PLANAR_PROFILE")
    require(profile.get("format") == expected_format,
            "realization profile format is unsupported")
    require(profile.get("mesh_dimensions") == [mesh["nx"], mesh["ny"]],
            "realization profile cell counts differ from input")
    close_sequence(profile["origin"], origin,
                   "realization profile origin differs from input",
                   rel_tol=1e-6, abs_tol=1e-7)
    close_sequence(profile["spacing"], spacing,
                   "realization profile spacing differs from input",
                   rel_tol=1e-6, abs_tol=1e-7)
    close_sequence(profile["dimensions"], extents,
                   "realization profile physical extents differ from input",
                   rel_tol=1e-6, abs_tol=1e-7)

    record = json.loads(record_path.read_text(encoding="utf-8"))
    if case["physics"] == "heat" or case["benchmark"] == "mbb_half":
        record_mesh = record["mesh"]
        close_sequence(record_mesh["origin"], origin,
                       "realization record origin differs from input",
                       rel_tol=1e-6, abs_tol=1e-7)
        close_sequence(record_mesh["spacing"], spacing,
                       "realization record spacing differs from input",
                       rel_tol=1e-6, abs_tol=1e-7)
        close_sequence(record_mesh["physical_dimensions"], extents,
                       "realization record extents differ from input",
                       rel_tol=1e-6, abs_tol=1e-7)
    else:
        close_sequence(record["mesh"]["spacing"], spacing,
                       "elasticity realization record spacing differs from input",
                       rel_tol=1e-6, abs_tol=1e-7)

    analysis = json.loads(reanalysis_path.read_text(encoding="utf-8"))
    close_sequence(analysis["origin"], origin,
                   "solid reanalysis origin differs from input",
                   rel_tol=1e-6, abs_tol=1e-7)
    analysis_extents = (analysis["physical_dimensions"] if case["physics"] == "heat"
                        else analysis["dimensions"])
    close_sequence(analysis_extents, extents,
                   "solid reanalysis extents differ from input",
                   rel_tol=1e-6, abs_tol=1e-7)
    retained = sum(sum(row) for row in profile["mask"])
    require(analysis.get("retained_cells") == retained,
            "solid reanalysis cell count differs from realization profile")
    metric_key = ("relative_heat_imbalance" if case["physics"] == "heat"
                  else "relative_vertical_force_imbalance")
    residual_key = "relative_free_residual"
    for key in (metric_key, residual_key):
        value = analysis.get(key)
        require(isinstance(value, (int, float)) and math.isfinite(value) and
                0.0 <= value <= 1e-6,
                f"solid reanalysis {key} is invalid: {value!r}")

    print(f"{case['physics']} 2D generated geometry verified for {prefix}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("usage: check_geometry_outputs.py OUTPUT_PREFIX CASE_JSON")
    check(sys.argv[1], sys.argv[2])

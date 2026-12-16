#!/usr/bin/env python3
"""Audit the cooled-face cube against its uniform Q1 solution and heat balance."""
import argparse
import json
import math
from pathlib import Path


def check(case, initial, final, solid, realization):
    load = case["load"]
    if (load.get("source_regions") or load.get("cases") or load.get("sampled_source") or
            "sink_patch_3d" in load or load.get("sink", {}) not in ({}, {
                "center_y": 0.5, "width_y": 1.0})):
        raise ValueError("analytic check requires uniform generation and a full x_min sink")
    mesh = case["mesh"]
    lx, ly, lz = (float(mesh[k]) for k in ("width", "height", "depth"))
    nx = int(mesh["nx"])
    source = float(case["load"]["heat_source"])
    opt = case.get("resolved", {}).get("optimization", case["optimization"])
    if (opt.get("material_interpolation", "SIMP") != "SIMP" or
            opt.get("design_filter") == "three_field_projected"):
        raise ValueError("analytic check requires uniform SIMP density")
    rho = float(opt["volume_fraction"])
    floor = float(opt.get("minimum_conductivity_ratio", 0.001))
    conductivity = float(case["material"]["thermal_conductivity"]) * (
        floor + (1-floor) * rho**float(opt.get("penalty", 3)))
    h, area = lx/nx, ly*lz
    exact = source**2 * area * lx**3 / (3*conductivity)
    discrete = exact - source**2 * area * lx * h**2 / (12*conductivity)
    heat = source * area * lx
    solid_heat = source * realization["geometry"]["enclosed_volume"]
    rel = lambda a, b: abs(a-b) / max(abs(b), 1e-300)
    metrics = {
        "analytic_continuum_compliance": exact,
        "analytic_q1_compliance": discrete,
        "initial_q1_relative_error": rel(initial["thermal_compliance"], discrete),
        "generated_heat": heat,
        "initial_reaction_relative_error": rel(initial["sink_heat_rate"], heat),
        "final_reaction_relative_error": rel(final["sink_heat_rate"], heat),
        "solid_expected_heat": solid_heat,
        "solid_reaction_relative_error": rel(solid["sink_heat_rate"], solid_heat),
        "raw_q1_boundary_gradient_heat": source * area * (lx-h/2),
        "response_comparison_max": max(initial["comparison"]["relative_error"],
                                       final["comparison"]["relative_error"]),
        "max_free_residual": max(x["relative_free_residual"] for x in (initial, final, solid)),
    }
    for key in ("initial_q1_relative_error", "initial_reaction_relative_error",
                "final_reaction_relative_error", "solid_reaction_relative_error",
                "max_free_residual"):
        if not math.isfinite(metrics[key]) or metrics[key] > 1e-8:
            raise ValueError(f"{key} exceeds 1e-8: {metrics[key]}")
    if metrics["response_comparison_max"] > 2e-6:
        raise ValueError("independent response comparison exceeds 2e-6")
    return metrics


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case", type=Path)
    p.add_argument("archive", type=Path)
    args = p.parse_args()
    read = lambda path: json.loads(path.read_text(encoding="utf-8"))
    result = check(read(args.case), *(read(args.archive / name) for name in (
        "independent-reference-initial.json", "independent-reference-final.json",
        "reanalysis.json", "solid.realization.json")))
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Summarize measured large-grid scientific option pairs from scale manifests."""

import argparse
from collections import defaultdict
from itertools import combinations, product
import json
import math
from pathlib import Path


AXES = {
    "optimizer": ("OC", "MMA"),
    "mapping": ("identity", "one_field_sensitivity", "two_field_density",
                "single_fixed", "single_continued",
                "robust_fixed", "robust_continued"),
    "material": ("SIMP_linear", "SIMP_fixed", "SIMP_continued",
                 "RAMP_linear", "RAMP_fixed", "RAMP_continued"),
    "regularization": ("none", "gradient", "double_well", "phase_field"),
}
GRIDS = {
    ("elasticity", 2): (512, 256),
    ("elasticity", 3): (64, 32, 32),
    ("heat", 2): (512, 256),
    ("heat", 3): (40, 40, 40),
}


def classify(case, protocol):
    opt = case["settings"]["optimization"]
    mapping = opt["design_filter"]
    if mapping == "three_field_projected":
        kind = "robust" if opt["projection_mode"] == "robust_three_field" else "single"
        schedule = ("continued" if opt["projection_beta_continuation_iterations"]
                    and opt["projection_beta"] != opt["projection_beta_final"]
                    else "fixed")
        mapping = f"{kind}_{schedule}"
    law = opt["material_interpolation"]
    start, end, count = (
        (opt["penalty"], opt["penalty_final"], opt["penalty_continuation_iterations"])
        if law == "SIMP" else
        (opt["ramp_parameter"], opt["ramp_parameter_final"],
         opt["ramp_parameter_continuation_iterations"]))
    linear = 1.0 if law == "SIMP" else 0.0
    schedule = ("continued" if count and start != end else
                "linear" if start == linear else "fixed")
    output = protocol["current_cli_output"]["density_field"]
    realized = (protocol["requested_output_cadence"] != "optimization_only" and
                case["settings"]["realization"]["enabled"])
    checkpoint = protocol.get("restart_checkpoint", {}).get("enabled", False)
    return {
        "optimizer": case["optimizer"],
        "mapping": mapping,
        "material": f"{law}_{schedule}",
        "regularization": opt["regularization_type"],
        "solver": f'{case["operator_representation"]}|{case["linear_solver"]}|'
                  f'{case["settings"].get("preconditioner", "automatic")}',
        "filter_storage": opt.get("filter_storage", "csr"),
        "output": f"density_{output}|realization_{'on' if realized else 'off'}",
        "checkpoint": "on" if checkpoint else "off",
    }


def accepted(manifest):
    if manifest.get("status") != "completed":
        return False
    measurements = manifest["measurements"]
    residuals = measurements.get("true_linear_residuals") or {}
    maxima = [entry["maximum"] for entry in residuals.values()
              if isinstance(entry, dict) and entry.get("maximum") is not None]
    volume = measurements.get("final_volume_fraction")
    target = manifest["case"]["optimization"]["volume_fraction"]
    return (bool(maxima) and all(math.isfinite(v) and v <= 1e-8 for v in maxima)
            and volume is not None and math.isfinite(volume) and volume <= target + 0.001)


def summarize(root):
    observed = {grid: defaultdict(dict) for grid in GRIDS}
    for path in sorted(Path(root).rglob("scale-manifest.json")):
        manifest = json.loads(path.read_text(encoding="utf-8"))
        case = manifest.get("case", {})
        grid = (case.get("physics"), case.get("dimension"))
        if grid not in GRIDS or not accepted(manifest):
            continue
        settings = case.get("settings", {})
        if (not isinstance(settings.get("optimization"), dict) or
                "design_filter" not in settings["optimization"] or
                "current_cli_output" not in manifest.get("protocol", {})):
            continue
        mesh = case["mesh"]
        counts = tuple(mesh.get(key) for key in ("nx", "ny", "nz")[:grid[1]])
        if counts != GRIDS[grid] or case["backend"] != "serial":
            continue
        values = classify(case, manifest["protocol"])
        for axis, value in values.items():
            observed[grid][axis].setdefault(value, str(path))
        for a, b in combinations(AXES, 2):
            if values[a] in AXES[a] and values[b] in AXES[b]:
                pair = f"{a}={values[a]} + {b}={values[b]}"
                observed[grid]["pairs"].setdefault(pair, str(path))
    result = {}
    for grid, entries in observed.items():
        missing = []
        for a, b in combinations(AXES, 2):
            for av, bv in product(AXES[a], AXES[b]):
                pair = f"{a}={av} + {b}={bv}"
                if pair not in entries["pairs"]:
                    missing.append(pair)
        result[f"{grid[0]}_{grid[1]}d"] = {
            "observed": dict(entries), "missing_scientific_pairs": missing,
            "covered_scientific_pairs": len(entries["pairs"]),
        }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="directory containing scale manifests")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    output = json.dumps(summarize(args.root), indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.write_text(output, encoding="utf-8")
    else:
        print(output, end="")


if __name__ == "__main__":
    main()

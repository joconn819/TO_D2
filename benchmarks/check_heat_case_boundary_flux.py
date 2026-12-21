#!/usr/bin/env python3
"""Verify per-load heat flux and sink overrides with independent Q1 assembly."""
import argparse
from copy import deepcopy
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from density_input import read_vtu_density  # noqa: E402

spec = importlib.util.spec_from_file_location(
    "heat_reference", ROOT / "benchmarks/heat-two-hotspot-reference.py")
reference = importlib.util.module_from_spec(spec)
spec.loader.exec_module(reference)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("run_directory", type=Path)
    args = parser.parse_args()
    case = json.loads(args.case.read_text())
    prefix = args.run_directory / case["name"]
    summary = json.loads(prefix.with_suffix(".optimization.json").read_text())
    grid = read_vtu_density(prefix.with_suffix(".vtu"))
    initial = np.full((grid.ny, grid.nx), case["optimization"]["volume_fraction"])
    final = np.asarray(grid.density)
    results = {}
    for load, native in zip(case["load"]["cases"], summary["load_case_responses"], strict=True):
        if load["name"] != native["name"]:
            raise ValueError("case order mismatch")
        single = deepcopy(case)
        single["load"] = {"heat_source": load["heat_source"],
                          "source_regions": load["source_regions"],
                          "boundary_fluxes": load.get("boundary_fluxes", {}),
                          "sink": case["load"]["sink"]}
        if "sink_patch" in load:
            lo, hi = load["sink_patch"]["ranges"]["y"]
            single["load"]["sink"] = {"center_y": (lo+hi)/2, "width_y": hi-lo}
        phases = {}
        for phase, density in (("initial", initial), ("final", final)):
            ref = reference.solve(single, density)
            expected = native[f"{phase}_response"]
            error = abs(ref["thermal_compliance"]-expected) / abs(expected)
            if error > 2e-6 or ref["relative_heat_imbalance"] > 1e-9:
                raise ValueError(f'{load["name"]} {phase} failed: {error}')
            phases[phase] = {"native": expected, "reference": ref["thermal_compliance"],
                             "relative_error": error, "sink_heat_rate": ref["sink_heat_rate"],
                             "boundary_heat": ref["prescribed_boundary_heat"]}
        results[load["name"]] = phases
    for phase in ("initial", "final"):
        values = [v[phase]["native"] for v in results.values()]
        expected = (max(values) if case["load"]["aggregation"] == "worst_case"
                    else sum(v * load["weight"] for v, load in zip(values, case["load"]["cases"])))
        if abs(expected-summary[f"{phase}_objective"]) > 1e-8 * max(1, abs(expected)):
            raise ValueError(f"{phase} aggregation mismatch")
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()

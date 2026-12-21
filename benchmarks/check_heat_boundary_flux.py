#!/usr/bin/env python3
"""Check a generated heat-flux run against independent Q1 and 1D solutions."""
import argparse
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
    nx, ny = grid.nx, grid.ny
    rho = case["optimization"]["volume_fraction"]
    opt = case["optimization"]
    floor = opt.get("minimum_conductivity_ratio", 0.001)
    k = case["material"]["thermal_conductivity"] * (floor + (1-floor)*rho**opt["penalty"])
    q = case["load"]["heat_source"]
    g = case["load"]["boundary_fluxes"]["x_max"]
    width, height = case["mesh"]["width"], case["mesh"]["height"]
    # For a uniform source and right-face influx, the exact Q1 solution
    # is independent of y. Its x-gradient is the cell average of g+q*(width-x).
    analytic = height * (g*g*width + g*q*width**2 + q*q*width**3/3 -
                         q*q*width**3/(12*nx**2)) / k
    result = {"analytic_initial": analytic}
    for phase, density in (("initial", np.full((ny, nx), rho)),
                           ("final", np.asarray(grid.density))):
        response = reference.solve(case, density)
        expected = summary[f"{phase}_objective"]
        error = abs(response["thermal_compliance"]-expected)/abs(expected)
        if error > 2e-6 or response["relative_free_residual"] > 1e-9 or response["relative_heat_imbalance"] > 1e-9:
            raise ValueError(f"{phase} Q1 check failed: {response}, error={error}")
        result[phase] = {"native": expected, "reference": response["thermal_compliance"],
                         "relative_error": error,
                         "sink_heat_rate": response["sink_heat_rate"],
                         "prescribed_boundary_heat": response["prescribed_boundary_heat"]}
    error = abs(analytic-summary["initial_objective"])/analytic
    if error > 2e-8:
        raise ValueError(f"analytic initial check failed: {error}")
    result["analytic_relative_error"] = error
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Compare native two-sink fields with independent Q1 heat solves."""
import argparse
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from density_input import read_vtu_density  # noqa: E402
spec = importlib.util.spec_from_file_location("heat_reference",
                                               ROOT / "benchmarks/heat-two-hotspot-reference.py")
reference = importlib.util.module_from_spec(spec)
spec.loader.exec_module(reference)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("case", "density", "summary"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    case = json.loads(args.case.read_text())
    summary = json.loads(args.summary.read_text())
    grid = read_vtu_density(args.density)
    if (grid.nx, grid.ny) != (case["mesh"]["nx"], case["mesh"]["ny"]):
        raise ValueError("density grid does not match case")
    fields = {"initial": np.full((grid.ny, grid.nx), case["optimization"]["volume_fraction"]),
              "final": np.asarray(grid.density)}
    result = {}
    for phase, density in fields.items():
        response = reference.solve(case, density)
        expected = summary[f"{phase}_objective"]
        error = abs(response["thermal_compliance"]-expected)/abs(expected)
        if (error > 2e-6 or response["relative_free_residual"] > 1e-8 or
                response["relative_heat_imbalance"] > 1e-8 or
                abs(sum(response["sink_heat_rates"])-response["sink_heat_rate"]) > 1e-8):
            raise ValueError(f"{phase} reference failed")
        result[phase] = {"response": response, "relative_error": error}
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

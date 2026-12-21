#!/usr/bin/env python3
"""Check a projected-displacement objective against independent Q1 solves."""
import argparse
import json
from pathlib import Path

import numpy as np

from displacement_constraint_reference import _read_density_vtu, solve_q1_cantilever


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    case = json.loads(args.case.read_text())
    prefix = args.directory / case["name"]
    summary = json.loads(prefix.with_suffix(".optimization.json").read_text())
    projection = case["response"]["projection"]
    case["constraints"] = [projection]
    nx, ny = case["mesh"]["nx"], case["mesh"]["ny"]
    fields = {"initial": np.full((ny, nx), case["optimization"]["volume_fraction"]),
              "final": _read_density_vtu(prefix.with_suffix(".vtu"), nx, ny)}
    results = {}
    for phase, density in fields.items():
        ref = solve_q1_cantilever(case, density, load_mode="exact_patch")
        raw = ref["displacement_projection"]
        expected = summary[f"{phase}_objective"]
        error = abs(raw/projection["scale"] - expected) / max(abs(expected), 1e-300)
        raw_error = abs(raw-summary["objective_response"][phase]) / max(abs(raw), 1e-300)
        if max(error, raw_error) > 2e-6 or ref["relative_free_residual"] > 1e-8:
            raise ValueError(f"{phase} objective mismatch: {error}, {raw_error}")
        results[phase] = {"projection": raw, "normalized_objective": expected,
                          "relative_error": error, "raw_relative_error": raw_error}
    if results["final"]["normalized_objective"] >= results["initial"]["normalized_objective"]:
        raise ValueError("objective did not decrease in the bounded fixture")
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()

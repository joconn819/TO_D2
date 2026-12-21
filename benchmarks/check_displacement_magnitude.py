#!/usr/bin/env python3
"""Check point displacement magnitude against independent Q1 assembly."""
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
    constraint = case["constraints"][0]
    case["constraints"] = [dict(constraint, direction=[1, 0])]
    nx, ny = case["mesh"]["nx"], case["mesh"]["ny"]
    fields = (("initial", np.full((ny, nx), case["optimization"]["volume_fraction"])),
              ("final", _read_density_vtu(prefix.with_suffix(".vtu"), nx, ny)))
    result = {}
    native = summary["response_constraints"][0]
    if native["type"] != "displacement_magnitude":
        raise ValueError("unexpected response type")
    for phase, density in fields:
        ref = solve_q1_cantilever(case, density, load_mode="exact_patch")
        magnitude = float(np.linalg.norm(ref["point_displacement"]))
        error = abs(magnitude-native[phase])/max(1e-12, magnitude)
        if error > 2e-6 or ref["relative_free_residual"] > 1e-8:
            raise ValueError(f"{phase} magnitude mismatch {error}")
        result[phase] = {"point_displacement": ref["point_displacement"],
                         "magnitude": magnitude, "relative_error": error}
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

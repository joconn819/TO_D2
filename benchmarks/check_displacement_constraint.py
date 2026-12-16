#!/usr/bin/env python3
"""Compare a native displacement constraint with independent Q1 solves."""
import argparse
import json
from pathlib import Path

import numpy as np
from displacement_constraint_reference import _read_density_vtu, solve_q1_cantilever


def check(case, field, summary):
    nx, ny = (case["mesh"][k] for k in ("nx", "ny"))
    densities = {"initial": np.full((ny, nx), case["optimization"]["volume_fraction"]),
                 "final": _read_density_vtu(field, nx, ny)}
    result = {}
    for phase, density in densities.items():
        reference = solve_q1_cantilever(case, density, load_mode="exact_patch")
        expected = {"compliance": summary[f"{phase}_objective"],
                    "displacement_projection": summary["response_constraints"][0][phase]}
        errors = {key: abs(reference[key]-value)/max(abs(value), 1e-300)
                  for key, value in expected.items()}
        if (max(errors.values()) > 2e-6 or reference["relative_free_residual"] > 1e-8 or
                reference["relative_vertical_force_imbalance"] > 1e-8):
            raise ValueError(f"{phase} response or equilibrium check failed")
        result[phase] = {"reference": reference, "relative_errors": errors}
    bound = case["constraints"][0]["upper_bound"]
    if result["final"]["reference"]["displacement_projection"] > bound*(1+2e-6):
        raise ValueError("final displacement exceeds the bound")
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case", type=Path)
    p.add_argument("density", type=Path)
    p.add_argument("summary", type=Path)
    args = p.parse_args()
    result = check(json.loads(args.case.read_text()), args.density,
                   json.loads(args.summary.read_text()))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

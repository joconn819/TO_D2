#!/usr/bin/env python3
"""Audit the fixed-budget 3D MMA line-search pilot histories."""
import argparse
import csv
import json
from pathlib import Path


def audit(directory, name, require_descent):
    prefix = directory / name
    summary = json.loads(prefix.with_suffix(".optimization.json").read_text())
    with prefix.with_suffix(".csv").open() as stream:
        history = list(csv.DictReader(stream))
    with prefix.with_suffix(".linear-solves.csv").open() as stream:
        solves = list(csv.DictReader(stream))
    if len(history) != summary["iterations"] + 1 or not solves:
        raise ValueError("inconsistent history")
    volume_error = max(abs(float(row["volume_fraction"])-.4) for row in history)
    residual = max(float(row["relative_true_residual"]) for row in solves)
    fixed = [float(row["compliance"]) for row in history
             if abs(float(row["material_parameter"])-2.4) < 1e-12]
    increase = max((b-a for a, b in zip(fixed, fixed[1:])), default=0.)
    if volume_error > 1e-8 or residual > 1.01e-8 or (require_descent and increase > 1e-10):
        raise ValueError("volume, residual or descent check failed")
    return dict(iterations=summary["iterations"], stop_reason=summary["stop_reason"],
                final_objective=summary["final_objective"],
                final_change=float(history[-1]["max_design_change"]),
                max_volume_error=volume_error, max_linear_residual=residual,
                max_fixed_parameter_increase=increase, state_solves=len(solves))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("search", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = dict(baseline=audit(args.baseline, "c3-mma-baseline-3d-pilot", False),
                  search=audit(args.search, "c3-mma-line-search-3d-pilot", True))
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")

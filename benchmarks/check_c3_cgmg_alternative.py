#!/usr/bin/env python3
"""Audit the bounded native CGMG alternative to the plain-CG screen."""
import argparse
import csv
import json
from pathlib import Path


def audit(directory):
    prefix = directory / "c3-cgmg-alternative-2d-20"
    summary = json.loads(prefix.with_suffix(".optimization.json").read_text())
    with prefix.with_suffix(".csv").open() as stream:
        history = list(csv.DictReader(stream))
    with prefix.with_suffix(".linear-solves.csv").open() as stream:
        solves = list(csv.DictReader(stream))
    if (summary["iterations"] != 20 or summary["stop_reason"] != "iteration_limit"
            or len(history) != 21 or not solves):
        raise ValueError("unexpected stop or missing history")
    residual = max(float(row["relative_true_residual"]) for row in solves)
    volume_error = max(abs(float(row["volume_fraction"]) - .4) for row in history)
    if residual > 5.01e-9 or volume_error > 1e-8:
        raise ValueError("residual or volume gate failed")
    if summary["final_objective"] >= summary["initial_objective"]:
        raise ValueError("objective did not decrease")
    return dict(iterations=20, stop_reason=summary["stop_reason"],
                initial_objective=summary["initial_objective"],
                final_objective=summary["final_objective"], solves=len(solves),
                max_linear_iterations=max(int(row["iterations"]) for row in solves),
                max_true_residual=residual, max_volume_error=volume_error,
                final_change=float(history[-1]["max_design_change"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(audit(args.directory), indent=2, allow_nan=False) + "\n")

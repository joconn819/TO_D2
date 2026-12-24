#!/usr/bin/env python3
"""Audit fixed-filter prismatic cantilever optimization fields across three grids."""
import argparse
import csv
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"realization"))
from density_grid_3d import read_vtu_density_3d

CASES = ROOT/"cases"
ARCHIVE = ROOT/"docs/assets/data/prismatic-cantilever-20261216"


def inspect(n, directory):
    stem = f"prismatic-cantilever-3d-{n}"
    case = json.loads((CASES/f"{stem}.json").read_text())
    summary = json.loads((directory/f"{stem}.optimization.json").read_text())
    with (directory/f"{stem}.csv").open() as stream:
        history = list(csv.DictReader(stream))
    with (directory/f"{stem}.linear-solves.csv").open() as stream:
        solves = list(csv.DictReader(stream))
    grid = read_vtu_density_3d(directory/f"{stem}.vtu")
    rho = np.asarray(grid.density)
    if rho.shape != (n//2, n//2, n) or not np.all(np.isfinite(rho)):
        raise ValueError("invalid density grid")
    if np.min(rho) < 0 or np.max(rho) > 1:
        raise ValueError("density outside bounds")
    opt = case["optimization"]
    updates = summary["iterations"]
    if len(history) != updates+1 or len(solves) != updates+1:
        raise ValueError("incomplete optimization or solve history")
    if [int(row["iteration"]) for row in history] != list(range(updates+1)):
        raise ValueError("history iteration mismatch")
    changes = [float(row["max_design_change"]) for row in history]
    tolerance = opt["change_tolerance"]
    if summary["stop_reason"] == "change_tolerance":
        if changes[-1] > tolerance or any(v <= tolerance for v in changes[1:-1]):
            raise ValueError("incorrect change stop")
    elif summary["stop_reason"] != "iteration_limit" or updates != opt["iterations"]:
        raise ValueError("incorrect iteration stop")
    max_residual = max(float(row["relative_true_residual"]) for row in solves)
    if max_residual > 1e-8 or abs(float(rho.mean())-opt["volume_fraction"]) > 1e-7:
        raise ValueError("volume or residual gate failed")
    return case, summary, rho, dict(grid=[n, n//2, n//2], updates=updates,
        stop=summary["stop_reason"], final_change=changes[-1],
        compliance=summary["final_objective"], volume=float(rho.mean()),
        maximum_linear_residual=max_residual)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fine-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    levels = [inspect(n, d) for n, d in ((12, ARCHIVE), (24, ARCHIVE), (48, args.fine_dir))]
    base = levels[0][0]
    for case, _, _, _ in levels[1:]:
        for key in ("material", "load", "optimizer", "linear_solver", "operator_representation"):
            if case[key] != base[key]:
                raise ValueError(f"unmatched {key}")
        for key in ("volume_fraction", "filter_radius", "move_limit", "change_tolerance"):
            if case["optimization"][key] != base["optimization"][key]:
                raise ValueError(f"unmatched {key}")
        for key in ("width", "height", "depth"):
            if case["mesh"][key] != base["mesh"][key]:
                raise ValueError(f"unmatched {key}")
    comparisons = []
    for (_, _, coarse, a), (_, _, fine, b) in zip(levels, levels[1:]):
        restricted = fine.reshape(coarse.shape[0], 2, coarse.shape[1], 2,
                                  coarse.shape[2], 2).mean(axis=(1, 3, 5))
        comparisons.append(dict(relative_compliance_change=b["compliance"]/a["compliance"]-1,
            mean_absolute_density_difference=float(np.mean(np.abs(restricted-coarse))),
            threshold_agreement=float(np.mean((restricted >= .5) == (coarse >= .5)))))
    result = dict(levels=[row[3] for row in levels], comparisons=comparisons,
                  qualification="fixed-filter ladder; iteration-limited levels do not establish convergence")
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

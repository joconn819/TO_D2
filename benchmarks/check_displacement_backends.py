#!/usr/bin/env python3
"""Compare two displacement runs and check recorded linear residuals."""
import argparse
import csv
import json
from pathlib import Path


def read(directory, name):
    prefix = directory / name
    summary = json.loads(prefix.with_suffix(".optimization.json").read_text())
    with prefix.with_suffix(".csv").open() as stream:
        history = list(csv.DictReader(stream))
    with prefix.with_suffix(".linear-solves.csv").open() as stream:
        solves = list(csv.DictReader(stream))
    return summary, history, solves


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("serial", type=Path)
    parser.add_argument("cuda", type=Path)
    args = parser.parse_args()
    name = json.loads(args.case.read_text())["name"]
    a, ha, sa = read(args.serial, name)
    b, hb, sb = read(args.cuda, name)
    if len(ha) != len(hb) or not sa or not sb:
        raise ValueError("missing or mismatched history")
    gaps = {}
    for key in ("volume_fraction", "displacement_magnitude" if "displacement_magnitude" in ha[0]
                else "displacement_projection",
                "objective" if "objective" in ha[0] else "compliance"):
        gaps[key] = max(abs(float(x[key])-float(y[key])) /
                        max(1., abs(float(x[key])), abs(float(y[key])))
                        for x, y in zip(ha, hb))
    residual = max(float(row["relative_true_residual"]) for row in sa+sb)
    if max(gaps.values()) > 2e-6 or residual > 1e-10:
        raise ValueError(f"parity or residual check failed: {gaps}, {residual}")
    print(json.dumps({"history_rows": len(ha), "scaled_history_gaps": gaps,
                      "max_true_residual": residual,
                      "serial_solve_count": len(sa), "cuda_solve_count": len(sb),
                      "serial_final_objective": a["final_objective"],
                      "cuda_final_objective": b["final_objective"]}, indent=2))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Validate archived equal-DoF Q1/Q2 32-cube response runs."""

import argparse
import csv
import json
from pathlib import Path
import re


PHYSICS = ("heat", "elasticity")
EXPECTED_CELLS = {"q1": [32, 32, 32], "q2": [16, 16, 16]}


def read_run(directory: Path, physics: str, order: str) -> dict:
    name = f"{physics}-3d-q{1 if order == 'q1' else 2}-{32 if order == 'q1' else 16}cube-matrix-free-fixed-reference"
    case = json.loads((directory / "case.json").read_text(encoding="utf-8"))
    resolved = json.loads((directory / f"{name}.resolved.json").read_text(encoding="utf-8"))
    result = json.loads((directory / f"{name}.optimization.json").read_text(encoding="utf-8"))
    timing = json.loads((directory / f"{name}.timing.json").read_text(encoding="utf-8"))
    with (directory / f"{name}.linear-solves.csv").open(newline="") as stream:
        traces = list(csv.DictReader(stream))
    gnu_time = (directory / "gnu-time.txt").read_text(encoding="utf-8")
    elapsed = re.search(
        r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): ([^\n]+)",
        gnu_time,
    )
    rss = re.search(r"Maximum resident set size \(kbytes\): (\d+)", gnu_time)
    if not elapsed or not rss or len(traces) != 1:
        raise ValueError(f"incomplete run records under {directory}")

    mesh = resolved["mesh"]
    cells = [mesh["nx"], mesh["ny"], mesh["nz"]]
    if cells != EXPECTED_CELLS[order]:
        raise ValueError(f"{physics} {order} has unexpected mesh {cells}")
    if (resolved["physics"] != physics or resolved["dimension"] != 3 or
            resolved["operator_representation"] != "matrix_free" or
            resolved["linear_solver"] != "CGJacobi" or
            resolved["discretization"]["polynomial_degree"] !=
            (1 if order == "q1" else 2)):
        raise ValueError(f"{physics} {order} run settings are inconsistent")
    if (result["stop_reason"] != "fixed_density_reference" or
            result["iterations"] != 0 or
            abs(result["volume_fraction"] - 0.4) > 1e-10 or
            abs(result["initial_objective"] - result["final_objective"]) > 1e-12):
        raise ValueError(f"{physics} {order} is not the expected fixed-density solve")
    trace = traces[0]
    residual = float(trace["relative_true_residual"])
    if residual > 1e-10 or int(trace["iterations"]) <= 0:
        raise ValueError(f"{physics} {order} failed the iterative solve tolerance")

    time_parts = elapsed.group(1).split(":")
    if len(time_parts) == 3:
        wall_seconds = int(time_parts[0]) * 3600 + int(time_parts[1]) * 60 + float(time_parts[2])
    else:
        wall_seconds = int(time_parts[0]) * 60 + float(time_parts[1])
    return {
        "polynomial_degree": 1 if order == "q1" else 2,
        "cells": cells,
        "global_dofs": result["optimization_dofs"],
        "response": result["final_objective"],
        "cg_iterations": int(trace["iterations"]),
        "relative_true_residual": residual,
        "wall_time_seconds": wall_seconds,
        "wall_time_display": elapsed.group(1),
        "peak_rss_kib": int(rss.group(1)),
        "solver": "CGJacobi",
        "operator": "matrix_free",
        "relative_tolerance": resolved["solver_options"]["relative_tolerance"],
        "application_call_seconds": timing["seconds"]["optimization_call"],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, default=Path(
        "docs/assets/data/3d-q1-32cube-refinement"))
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    summary = {
        "schema_version": 1,
        "classification": "internal fixed-density equal-DoF discretization comparison; not a literature reproduction or convergence certificate",
        "density": 0.4,
        "memory_cap_kib": 4 * 1024 * 1024,
        "threads": 1,
        "physics": {},
    }

    for physics in PHYSICS:
        q1 = read_run(args.data_root / physics, physics, "q1")
        q2 = read_run(args.data_root / "q2-16cube" / physics, physics, "q2")
        q1_resolved = json.loads((args.data_root / physics /
            f"{physics}-3d-q1-32cube-matrix-free-fixed-reference.resolved.json"
        ).read_text(encoding="utf-8"))
        q2_resolved = json.loads((args.data_root / "q2-16cube" / physics /
            f"{physics}-3d-q2-16cube-matrix-free-fixed-reference.resolved.json"
        ).read_text(encoding="utf-8"))
        if q1["global_dofs"] != q2["global_dofs"]:
            raise ValueError(f"{physics} Q1/Q2 global DoFs are not equal")
        for key in ("width", "height", "depth"):
            if q1_resolved["mesh"][key] != q2_resolved["mesh"][key]:
                raise ValueError(f"{physics} Q1/Q2 domain extent differs: {key}")
        for key in ("young_modulus", "poisson_ratio", "thermal_conductivity"):
            if q1_resolved["material"][key] != q2_resolved["material"][key]:
                raise ValueError(f"{physics} Q1/Q2 material differs: {key}")
        load_keys = (("heat_source", "sink_patch_3d") if physics == "heat"
                     else ("vertical_traction", "patch"))
        for key in load_keys:
            if q1_resolved["load"][key] != q2_resolved["load"][key]:
                raise ValueError(f"{physics} Q1/Q2 loading differs: {key}")
        summary["physics"][physics] = {
            "comparison": "Q1 32x32x32 vs Q2 16x16x16",
            "global_dofs_each": q1["global_dofs"],
            "q1": q1,
            "q2": q2,
            "relative_response_difference_q2_vs_q1":
                abs(q2["response"] - q1["response"]) / abs(q1["response"]),
            "signed_response_difference_percent_q2_vs_q1":
                100.0 * (q2["response"] / q1["response"] - 1.0),
        }

    output = args.output or args.data_root / "q1-q2-32cube-summary.json"
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()

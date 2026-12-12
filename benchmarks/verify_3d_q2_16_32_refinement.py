#!/usr/bin/env python3
"""Validate the fixed-density 3D Q2 16-cube/32-cube reference rung."""

import argparse
import csv
import json
from pathlib import Path
import re


PHYSICS = ("heat", "elasticity")


def read_run(directory: Path, physics: str, cells: int,
             require_residual: bool = True) -> dict:
    name = f"{physics}-3d-q2-{cells}cube-matrix-free-fixed-reference"
    case = json.loads((directory / "case.json").read_text(encoding="utf-8"))
    resolved = json.loads((directory / f"{name}.resolved.json").read_text(encoding="utf-8"))
    result = json.loads((directory / f"{name}.optimization.json").read_text(encoding="utf-8"))
    timing = json.loads((directory / f"{name}.timing.json").read_text(encoding="utf-8"))
    with (directory / f"{name}.linear-solves.csv").open(newline="") as stream:
        traces = list(csv.DictReader(stream))
    gnu_time = (directory / "gnu-time.txt").read_text(encoding="utf-8")
    elapsed = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): ([^\n]+)", gnu_time)
    rss = re.search(r"Maximum resident set size \(kbytes\): (\d+)", gnu_time)
    if not elapsed or not rss or len(traces) != 1:
        raise ValueError(f"incomplete run records under {directory}")

    mesh = resolved["mesh"]
    expected_cells = [cells, cells, cells]
    if [mesh[axis] for axis in ("nx", "ny", "nz")] != expected_cells:
        raise ValueError(f"{physics} Q2 {cells}-cube has unexpected mesh")
    if (resolved["physics"] != physics or resolved["dimension"] != 3 or
            resolved["discretization"]["polynomial_degree"] != 2 or
            resolved["operator_representation"] != "matrix_free" or
            resolved["linear_solver"] != "CGJacobi"):
        raise ValueError(f"{physics} Q2 {cells}-cube has unexpected solver settings")
    if (result["stop_reason"] != "fixed_density_reference" or result["iterations"] != 0 or
            abs(result["volume_fraction"] - 0.4) > 1e-10 or
            abs(result["initial_objective"] - result["final_objective"]) > 1e-12):
        raise ValueError(f"{physics} Q2 {cells}-cube is not a fixed-density reference")
    trace = traces[0]
    residual = float(trace["relative_true_residual"])
    if (require_residual and residual > 1e-10) or int(trace["iterations"]) <= 0:
        raise ValueError(f"{physics} Q2 {cells}-cube exceeds the true-residual gate")
    if resolved["solver_options"]["relative_tolerance"] > 1e-10:
        raise ValueError(f"{physics} Q2 {cells}-cube requested too loose a tolerance")

    parts = elapsed.group(1).split(":")
    seconds = (int(parts[0]) * 3600 + int(parts[1]) * 60 + float(parts[2])
               if len(parts) == 3 else int(parts[0]) * 60 + float(parts[1]))
    return {
        "polynomial_degree": 2,
        "cells": expected_cells,
        "global_dofs": result["optimization_dofs"],
        "response": result["final_objective"],
        "cg_iterations": int(trace["iterations"]),
        "relative_true_residual": residual,
        "wall_time_seconds": seconds,
        "wall_time_display": elapsed.group(1),
        "peak_rss_kib": int(rss.group(1)),
        "solver": "CGJacobi",
        "operator": "matrix_free",
        "backend": resolved["backend"],
        "relative_tolerance": resolved["solver_options"]["relative_tolerance"],
        "application_call_seconds": timing["seconds"]["optimization_call"],
        "case": case["name"],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path,
                        default=Path("docs/assets/data/3d-q2-32cube-refinement"))
    parser.add_argument("--q1-q2-root", type=Path,
                        default=Path("docs/assets/data/3d-q1-32cube-refinement"))
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    summary = {
        "schema_version": 1,
        "classification": "internal fixed-density Q2 h-refinement; not a literature reproduction or convergence certificate",
        "density": 0.4,
        "memory_cap_kib": 4 * 1024 * 1024,
        "threads": 1,
        "physics": {},
    }
    for physics in PHYSICS:
        q2_16 = read_run(args.q1_q2_root / "q2-16cube" / physics, physics, 16)
        q2_32 = read_run(args.data_root / physics, physics, 32)
        resolved_16 = json.loads((args.q1_q2_root / "q2-16cube" / physics /
            f"{physics}-3d-q2-16cube-matrix-free-fixed-reference.resolved.json"
        ).read_text(encoding="utf-8"))
        resolved_32 = json.loads((args.data_root / physics /
            f"{physics}-3d-q2-32cube-matrix-free-fixed-reference.resolved.json"
        ).read_text(encoding="utf-8"))
        for key in ("width", "height", "depth"):
            if resolved_16["mesh"][key] != resolved_32["mesh"][key]:
                raise ValueError(f"{physics} Q2 rung domain differs: {key}")
        for key in ("young_modulus", "poisson_ratio", "thermal_conductivity"):
            if resolved_16["material"][key] != resolved_32["material"][key]:
                raise ValueError(f"{physics} Q2 rung material differs: {key}")
        load_keys = ("heat_source", "sink_patch_3d") if physics == "heat" else ("vertical_traction", "patch")
        for key in load_keys:
            if resolved_16["load"][key] != resolved_32["load"][key]:
                raise ValueError(f"{physics} Q2 rung loading differs: {key}")
        summary["physics"][physics] = {
            "coarse": q2_16,
            "fine": q2_32,
            "relative_response_change_fine_vs_coarse":
                q2_32["response"] / q2_16["response"] - 1.0,
            "response_change_percent_fine_vs_coarse":
                100.0 * (q2_32["response"] / q2_16["response"] - 1.0),
        }

    cuda_heat_dir = args.data_root / "cuda-heat"
    if cuda_heat_dir.exists():
        cuda_heat = read_run(cuda_heat_dir, "heat", 32)
        cpu_heat = summary["physics"]["heat"]["fine"]
        if cuda_heat["backend"] != "cuda" or cuda_heat["global_dofs"] != cpu_heat["global_dofs"]:
            raise ValueError("CUDA heat check has a different backend or DoF count")
        summary["heat_cuda_design_backend"] = {
            **cuda_heat,
            "relative_response_difference_vs_cpu":
                abs(cuda_heat["response"] - cpu_heat["response"]) /
                abs(cpu_heat["response"]),
            "note": "Kokkos design backend is CUDA; deal.II finite-element solve remains CPU-side.",
        }

    first_attempt_dir = args.data_root / "elasticity-first-1e-10"
    if first_attempt_dir.exists():
        first_attempt = read_run(first_attempt_dir, "elasticity", 32,
                                 require_residual=False)
        if first_attempt["relative_true_residual"] <= 1e-10:
            raise ValueError("the archived first elasticity attempt is not a near-miss")
        summary["elasticity_first_attempt"] = {
            **first_attempt,
            "accepted": False,
            "note": "Recomputed residual narrowly exceeded the requested 1e-10 gate; strict-tolerance repeat is the accepted reference.",
        }

    output = args.output or args.data_root / "q2-16-to-32cube-summary.json"
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Summarize held-out Woodbury BESO swap estimates from CPU/CUDA run records."""

from __future__ import annotations

import argparse
import json
import math
import statistics
from pathlib import Path



def average_ranks(values: list[float]) -> list[float]:
    ordered = sorted(range(len(values)), key=values.__getitem__)
    ranks = [0.0] * len(values)
    i = 0
    while i < len(ordered):
        j = i + 1
        while j < len(ordered) and values[ordered[j]] == values[ordered[i]]:
            j += 1
        for k in range(i, j):
            ranks[ordered[k]] = 0.5 * (i + j - 1)
        i = j
    return ranks


def spearman(x: list[float], y: list[float]) -> float:
    rx, ry = average_ranks(x), average_ranks(y)
    mx, my = statistics.mean(rx), statistics.mean(ry)
    numerator = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    denominator = math.sqrt(sum((a - mx) ** 2 for a in rx) *
                            sum((b - my) ** 2 for b in ry))
    return numerator / denominator


def summarize_state(records: list[dict]) -> dict:
    direct = [r["direct_compliance_change"] for r in records]
    estimate = [r["woodbury_compliance_change"] for r in records]
    selected = min(range(len(records)), key=estimate.__getitem__)
    return {
        "iteration": records[0]["iteration"],
        "candidate_count": len(records),
        "sign_accuracy": sum((a <= 0.0) == (b <= 0.0)
                              for a, b in zip(estimate, direct)) / len(records),
        "spearman": spearman(estimate, direct),
        "mean_absolute_error": statistics.mean(
            abs(a - b) for a, b in zip(estimate, direct)),
        "maximum_absolute_error": max(
            abs(a - b) for a, b in zip(estimate, direct)),
        "top1_regret": direct[selected] - min(direct),
        "woodbury_factorization_seconds": records[0][
            "woodbury_factorization_seconds"],
        "woodbury_local_update_seconds": sum(
            r["woodbury_seconds"] for r in records),
        "direct_reanalysis_seconds": sum(
            r["direct_reanalysis_seconds"] for r in records),
    }


def read_run(prefix: Path) -> dict:
    return json.loads(prefix.with_suffix(".optimization.json").read_text())


def summarize_run(prefix: Path) -> tuple[dict, dict]:
    optimization = read_run(prefix)
    candidates = optimization["beso_candidate_reanalysis"]
    grouped: dict[int, list[dict]] = {}
    for row in candidates:
        grouped.setdefault(row["iteration"], []).append(row)
    states = [summarize_state(grouped[it]) for it in sorted(grouped)]
    held_out = states[1:]
    held = [r for r in candidates if r["iteration"] != states[0]["iteration"]]
    return optimization, {
        "candidate_count": len(candidates),
        "development_iteration": states[0]["iteration"],
        "state_metrics": states,
        "held_out": {
            "iterations": [s["iteration"] for s in held_out],
            "candidate_count": len(held),
            "sign_accuracy": sum(
                (r["woodbury_compliance_change"] <= 0.0) ==
                (r["direct_compliance_change"] <= 0.0) for r in held) / len(held),
            "mean_absolute_error": statistics.mean(
                abs(r["woodbury_compliance_change"] -
                    r["direct_compliance_change"]) for r in held),
            "maximum_absolute_error": max(
                abs(r["woodbury_compliance_change"] -
                    r["direct_compliance_change"]) for r in held),
            "mean_within_state_spearman": statistics.mean(
                s["spearman"] for s in held_out),
            "mean_top1_regret": statistics.mean(
                s["top1_regret"] for s in held_out),
            "woodbury_factorization_seconds_total": sum(
                s["woodbury_factorization_seconds"] for s in held_out),
            "woodbury_local_update_seconds_total": sum(
                s["woodbury_local_update_seconds"] for s in held_out),
            "direct_reanalysis_seconds_total": sum(
                s["direct_reanalysis_seconds"] for s in held_out),
        },
        "final_objective": optimization["final_objective"],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cpu-prefix", type=Path, required=True)
    parser.add_argument("--cuda-prefix", type=Path, required=True)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    cpu, cpu_summary = summarize_run(args.cpu_prefix)
    cuda, cuda_summary = summarize_run(args.cuda_prefix)
    a = cpu["beso_candidate_reanalysis"]
    b = cuda["beso_candidate_reanalysis"]
    if len(a) != len(b):
        raise SystemExit("CPU/CUDA candidate counts differ")
    cpu_by_pair = {(r["iteration"], r["add_cell"], r["remove_cell"]): r for r in a}
    cuda_by_pair = {(r["iteration"], r["add_cell"], r["remove_cell"]): r for r in b}
    if cpu_by_pair.keys() != cuda_by_pair.keys():
        raise SystemExit("CPU/CUDA sampled swap identities differ")
    summary = {
        "schema_version": 1,
        "classification": "diagnostic-only exact Woodbury finite-variation check; no estimator-guided moves",
        "physics": "2D plane-strain elasticity cantilever",
        "grid": [64, 32],
        "design_cells": 2048,
        "analysis_dofs": 4290,
        "filter": "one-field density-weighted sensitivity filter, radius 0.15 m",
        "target_volume_fraction": 0.4,
        "sampled_states": [31, 41, 51, 61, 71],
        "legal_swaps_per_state": 8,
        "cpu": cpu_summary,
        "cuda_design_backend": cuda_summary,
        "cpu_cuda": {
            "candidate_pairs_identical": True,
            "maximum_woodbury_difference": max(
                abs(cpu_by_pair[key]["woodbury_compliance_change"] -
                    cuda_by_pair[key]["woodbury_compliance_change"])
                for key in cpu_by_pair),
            "maximum_direct_reanalysis_difference": max(
                abs(cpu_by_pair[key]["direct_compliance_change"] -
                    cuda_by_pair[key]["direct_compliance_change"])
                for key in cpu_by_pair),
            "final_objective_difference": abs(
                cpu["final_objective"] - cuda["final_objective"]),
        },
        "interpretation": [
            "Woodbury uses the current assembled Q1 FE stiffness and signed local element stiffness changes; direct candidate reanalysis is the oracle.",
            "The estimator is not used to select BESO moves, and the density-weighted filter remains unchanged.",
            "The CUDA backend covers Kokkos design operations; deal.II FE assembly and solves remain host-side.",
        ],
    }
    rendered = json.dumps(summary, indent=2) + "\n"
    if args.output:
        args.output.write_text(rendered, encoding="utf-8")
    else:
        print(rendered, end="")


if __name__ == "__main__":
    main()

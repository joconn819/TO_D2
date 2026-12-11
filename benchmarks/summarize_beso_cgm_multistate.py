#!/usr/bin/env python3
"""Recompute diagnostic-only BESO candidate metrics from archived run JSON."""

from __future__ import annotations
import argparse
import json
import hashlib
import math
import statistics
from pathlib import Path


def average_ranks(values):
    ordered = sorted(range(len(values)), key=values.__getitem__)
    ranks = [0.0] * len(values)
    i = 0
    while i < len(ordered):
        j = i + 1
        while j < len(ordered) and values[ordered[j]] == values[ordered[i]]:
            j += 1
        rank = 0.5 * (i + j - 1)
        for k in range(i, j):
            ranks[ordered[k]] = rank
        i = j
    return ranks


def spearman(x, y):
    rx, ry = average_ranks(x), average_ranks(y)
    mx, my = statistics.mean(rx), statistics.mean(ry)
    denominator = math.sqrt(sum((v - mx) ** 2 for v in rx) *
                            sum((v - my) ** 2 for v in ry))
    return sum((a - mx) * (b - my) for a, b in zip(rx, ry)) / denominator


def selected_regret(records, score_key):
    chosen = min(records, key=lambda item: item[score_key])
    return chosen["direct_compliance_change"] - min(
        item["direct_compliance_change"] for item in records)


def score_state(records, iteration):
    direct = [r["direct_compliance_change"] for r in records]
    estimates = [r["cgm_compliance_change"] for r in records]
    woodbury = [r["woodbury_compliance_change"] for r in records]
    first_order = [r["first_order_compliance_change"] for r in records]
    return {
        "iteration": iteration,
        "candidate_count": len(records),
        "cgm_sign_accuracy": sum((a <= 0) == (b <= 0)
                                  for a, b in zip(estimates, direct)) / len(records),
        "cgm_spearman": spearman(estimates, direct),
        "cgm_mean_absolute_error": statistics.mean(
            abs(a - b) for a, b in zip(estimates, direct)),
        "cgm_median_abs_magnitude_ratio": statistics.median(
            abs(a) / abs(b) for a, b in zip(estimates, direct) if b != 0),
        "cgm_relative_residual_min": min(r["cgm_relative_residual"] for r in records),
        "cgm_relative_residual_median": statistics.median(
            r["cgm_relative_residual"] for r in records),
        "cgm_relative_residual_max": max(r["cgm_relative_residual"] for r in records),
        "best_direct_delta": min(direct),
        "cgm_top1_regret": selected_regret(records, "cgm_compliance_change"),
        "woodbury_sign_accuracy": sum((a <= 0) == (b <= 0)
                                        for a, b in zip(woodbury, direct)) / len(records),
        "woodbury_spearman": spearman(woodbury, direct),
        "woodbury_mean_absolute_error": statistics.mean(
            abs(a - b) for a, b in zip(woodbury, direct)),
        "woodbury_top1_regret": selected_regret(
            records, "woodbury_compliance_change"),
        "woodbury_max_absolute_error": max(
            abs(a - b) for a, b in zip(woodbury, direct)),
        "first_order_sign_accuracy": sum((a <= 0) == (b <= 0)
                                          for a, b in zip(first_order, direct)) / len(records),
        "first_order_spearman": spearman(first_order, direct),
        "first_order_mean_absolute_error": statistics.mean(
            abs(a - b) for a, b in zip(first_order, direct)),
        "first_order_top1_regret": selected_regret(
            records, "first_order_compliance_change"),
    }


def stl_digest(run_dir):
    solid = run_dir / "solid.stl"
    if solid.exists():
        return hashlib.sha256(solid.read_bytes()).hexdigest()
    sidecar = run_dir / "solid.sha256"
    return sidecar.read_text(encoding="utf-8").split()[0]


def summarize_variant(archive, cg_cap):
    run_dir = archive / f"cg{cg_cap}/cpu"
    optimization = json.loads((run_dir / "optimization.json").read_text())
    candidates = optimization["beso_candidate_reanalysis"]
    grouped = {}
    for candidate in candidates:
        grouped.setdefault(candidate["iteration"], []).append(candidate)
    states = [score_state(grouped[it], it) for it in sorted(grouped)]
    held_out = [state for state in states if state["iteration"] != states[0]["iteration"]]
    held_records = [c for c in candidates if c["iteration"] != states[0]["iteration"]]
    direct = [r["direct_compliance_change"] for r in held_records]
    estimates = [r["cgm_compliance_change"] for r in held_records]
    woodbury = [r["woodbury_compliance_change"] for r in held_records]
    first_order = [r["first_order_compliance_change"] for r in held_records]
    return {
        "maximum_cg_iterations": cg_cap,
        "state_metrics": states,
        "held_out": {
            "development_iteration": states[0]["iteration"],
            "held_out_iterations": [s["iteration"] for s in held_out],
            "candidate_count": len(held_records),
            "sign_accuracy": sum((a <= 0) == (b <= 0)
                                  for a, b in zip(estimates, direct)) / len(direct),
            "mean_absolute_error": statistics.mean(
                abs(a - b) for a, b in zip(estimates, direct)),
            "mean_within_state_spearman": statistics.mean(
                s["cgm_spearman"] for s in held_out),
            "mean_top1_regret": statistics.mean(s["cgm_top1_regret"]
                                                for s in held_out),
            "woodbury_sign_accuracy": sum((a <= 0) == (b <= 0)
                                            for a, b in zip(woodbury, direct)) / len(direct),
            "woodbury_mean_absolute_error": statistics.mean(
                abs(a - b) for a, b in zip(woodbury, direct)),
            "woodbury_mean_within_state_spearman": statistics.mean(
                s["woodbury_spearman"] for s in held_out),
            "woodbury_mean_top1_regret": statistics.mean(
                s["woodbury_top1_regret"] for s in held_out),
            "woodbury_max_absolute_error": max(
                s["woodbury_max_absolute_error"] for s in held_out),
            "maximum_relative_residual": max(
                r["cgm_relative_residual"] for r in held_records),
            "first_order_sign_accuracy": sum((a <= 0) == (b <= 0)
                                              for a, b in zip(first_order, direct)) / len(direct),
            "first_order_mean_absolute_error": statistics.mean(
                abs(a - b) for a, b in zip(first_order, direct)),
            "first_order_mean_top1_regret": statistics.mean(
                s["first_order_top1_regret"] for s in held_out),
        },
        "final_objective": optimization["final_objective"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=Path(
        "docs/assets/data/beso-cgm-multistate-64x32"))
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    archive = args.archive
    cpu = json.loads((archive / "cg40/cpu/optimization.json").read_text())
    cuda = json.loads((archive / "cg40/cuda/optimization.json").read_text())
    cpu_candidates = cpu["beso_candidate_reanalysis"]
    cuda_candidates = cuda["beso_candidate_reanalysis"]
    if len(cpu_candidates) != len(cuda_candidates):
        raise SystemExit("CPU/CUDA candidate counts differ")
    summary = {
        "schema_version": 1,
        "classification": "multi-state finite-change estimator validation; diagnostic only; no estimator-guided optimizer moves",
        "case": {"grid": [64, 32], "design_cells": 2048,
                 "analysis_dofs": 4290, "target_volume_fraction": 0.4,
                 "filter": "one-field density-weighted sensitivity filter",
                 "filter_radius_m": 0.15, "load_patch_width_fraction": 0.2,
                 "threads": 1, "process_memory_cap_gib": 8},
        "sampling": {"candidate_swaps_per_state": 8, "state_count": 5,
                     "state_interval_updates": 10,
                     "development_state_iteration": 31,
                     "held_out_state_iterations": [41, 51, 61, 71]},
        "estimator_comparison": {
            "40": summarize_variant(archive, 40),
            "160": summarize_variant(archive, 160),
        },
        "trajectory_and_backend": {
            "realized_stl_sha256": {
                "cg40_cpu": hashlib.sha256((archive / "cg40/cpu/solid.stl").read_bytes()).hexdigest(),
                "cg40_cuda": stl_digest(archive / "cg40/cuda"),
                "cg160_cpu": stl_digest(archive / "cg160/cpu"),
            },
            "final_compliance_cpu": cpu["final_objective"],
            "final_compliance_cuda": cuda["final_objective"],
            "cpu_cuda_stl_byte_identical": stl_digest(archive / "cg40/cpu") ==
                                              stl_digest(archive / "cg40/cuda"),
            "cpu_cuda_candidate_pairs_identical": all(
                (a["iteration"], a["add_cell"], a["remove_cell"]) ==
                (b["iteration"], b["add_cell"], b["remove_cell"])
                for a, b in zip(cpu_candidates, cuda_candidates)),
            "maximum_cpu_cuda_candidate_cgm_difference": max(
                abs(a["cgm_compliance_change"] - b["cgm_compliance_change"])
                for a, b in zip(cpu_candidates, cuda_candidates)),
            "maximum_cpu_cuda_candidate_woodbury_difference": max(
                abs(a["woodbury_compliance_change"] -
                    b["woodbury_compliance_change"])
                for a, b in zip(cpu_candidates, cuda_candidates)),
            "maximum_cpu_cuda_direct_difference": max(
                abs(a["direct_compliance_change"] - b["direct_compliance_change"])
                for a, b in zip(cpu_candidates, cuda_candidates)),
        },
        "limitations": [
            "This warm-started truncated candidate-state solve is not an independent implementation of the published FVSA/CGM derivation.",
            "Only one 2D cantilever, one density-weighted filter, and one optimization trajectory are sampled.",
            "Held-out predictions do not justify using this estimate to guide BESO moves.",
        ],
    }
    rendered = json.dumps(summary, indent=2) + "\n"
    if args.output:
        args.output.write_text(rendered, encoding="utf-8")
    else:
        print(rendered, end="")


if __name__ == "__main__":
    main()

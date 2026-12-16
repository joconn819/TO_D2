#!/usr/bin/env python3
"""Audit sampled stress peaks on saved KS L-bracket designs."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from compare_l_bracket_stress_2d import read_field
from compare_l_bracket_stress_3d import read_density
from l_bracket_stress_reference import LBracket
import numpy as np


def audit(directory, n, nz):
    if not ((nz == 0 and n in (20, 40, 80, 160)) or
            (n in (20, 40) and nz in (2, 4))):
        raise ValueError("audit supports 2D 20/40/80/160 and 3D 20/40 with 2/4 depth cells")
    model = LBracket(n, nz)
    field = (read_density(directory / "density.csv", n, nz) if nz
             else read_field(directory, n))
    density = np.array([field[tuple(origin)] for origin in model.origins])
    case = json.loads((directory / "case.json").read_text())
    constraint = case["constraints"][0]
    aggregation = constraint["aggregation"]
    if aggregation not in ("volume_normalized_log_mean_exp", "conservative_maximum"):
        raise ValueError("unsupported KS aggregation")
    parameter = constraint["ks_parameter"]
    metrics, _, _ = model.evaluate(density, parameter)
    with (directory / "history.csv").open(newline="") as stream:
        history = list(csv.DictReader(stream))
    if not history or [int(row["iteration"]) for row in history] != list(range(len(history))):
        raise ValueError("invalid history")
    bound, scale = constraint["upper_bound"], constraint["scale"]
    max_volume = max(float(row["volume_fraction"]) for row in history)
    max_stress_residual = max((float(row["ks_von_mises_stress"]) - bound) / scale
                              for row in history)
    max_state_residual = max(float(row.get("relative_solve_residual", row.get("relative_residual")))
                             for row in history)
    if (not all(map(math.isfinite, (max_volume, max_stress_residual, max_state_residual))) or
            max_volume > .4 + 1e-9 or max_stress_residual > 1e-6 + 1e-12 or
            max_state_residual > 1e-8):
        raise ValueError("history feasibility or state gate failed")
    final = history[-1]
    native_ks = float(final["ks_von_mises_stress"])
    native_compliance = float(final["compliance"])
    conservative_ks = metrics["ks"] + math.log(metrics["sample_count"]) / parameter
    case_ks = conservative_ks if aggregation == "conservative_maximum" else metrics["ks"]
    ks_gap = abs(case_ks - native_ks) / max(abs(native_ks), 1e-12)
    compliance_gap = abs(metrics["compliance"] - native_compliance) / abs(native_compliance)
    if max(ks_gap, compliance_gap) > 1e-6 or metrics["free_residual"] > 1e-8:
        raise ValueError(f"independent reanalysis failed: KS {ks_gap}, compliance {compliance_gap}")
    if aggregation == "conservative_maximum" and (
            metrics["sampled_maximum"] > case_ks + 1e-9 * bound or
            case_ks > bound + 1e-6 * constraint["scale"]):
        raise ValueError("conservative sampled stress bound failed")
    return {
        "directory": str(directory), "grid": [n, n] + ([nz] if nz else []),
        "ks_parameter": parameter, "stress_bound": bound,
        "aggregation": aggregation, "case_ks": case_ks,
        "normalized_ks": metrics["ks"], "sampled_maximum": metrics["sampled_maximum"],
        "sample_count": metrics["sample_count"],
        "peak_over_bound": metrics["sampled_maximum"] / bound,
        "conservative_ks": conservative_ks,
        "ks_relative_gap": ks_gap, "compliance_relative_gap": compliance_gap,
        "free_residual": metrics["free_residual"],
        "history_rows": len(history), "maximum_history_volume": max_volume,
        "maximum_history_normalized_stress_residual": max_stress_residual,
        "maximum_history_state_residual": max_state_residual,
        "sampling": "Q1 Gauss points in the case stress region; excludes specified neighborhoods",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", action="append", nargs=3, required=True,
                        metavar=("DIRECTORY", "N", "NZ"))
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    results = [audit(Path(directory), int(n), int(nz)) for directory, n, nz in args.case]
    content = json.dumps(results, indent=2) + "\n"
    if args.output:
        args.output.write_text(content)
    print(content, end="")


if __name__ == "__main__":
    main()

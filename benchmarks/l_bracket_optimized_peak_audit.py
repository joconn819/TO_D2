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
    if n not in (20, 40) or nz not in (0, 2, 4):
        raise ValueError("audit is bounded to 20/40 grids and 0/2/4 depth cells")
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
    final = history[-1]
    native_ks = float(final["ks_von_mises_stress"])
    native_compliance = float(final["compliance"])
    conservative_ks = metrics["ks"] + math.log(metrics["sample_count"]) / parameter
    case_ks = conservative_ks if aggregation == "conservative_maximum" else metrics["ks"]
    ks_gap = abs(case_ks - native_ks) / max(abs(native_ks), 1e-12)
    compliance_gap = abs(metrics["compliance"] - native_compliance) / abs(native_compliance)
    if max(ks_gap, compliance_gap) > 1e-6 or metrics["free_residual"] > 1e-8:
        raise ValueError(f"independent reanalysis failed: KS {ks_gap}, compliance {compliance_gap}")
    bound = constraint["upper_bound"]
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

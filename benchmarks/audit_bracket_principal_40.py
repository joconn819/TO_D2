#!/usr/bin/env python3
"""Independently audit bounded 3D principal-stress bracket runs."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from compare_l_bracket_stress_3d import read_density
from l_bracket_stress_reference import LBracket


def audit(directory, mode, case_path=None):
    case_path = case_path or ROOT / f"cases/l-bracket-3d-{mode}-principal-40.json"
    case = json.loads(case_path.read_text())
    constraint = case["constraints"][0]
    n, nz = case["mesh"]["nx"], case["mesh"]["nz"]
    prefix = directory / case["name"]
    with Path(str(prefix)+".history.csv").open() as stream:
        history = list(csv.DictReader(stream))
    key = f"ks_{mode}_principal_stress"
    sign = 1 if mode == "maximum" else -1
    bound = constraint["upper_bound" if sign > 0 else "lower_bound"]
    scale = constraint["scale"]
    if not history or [int(r["iteration"]) for r in history] != list(range(len(history))):
        raise ValueError("invalid history")
    volume = max(float(r["volume_fraction"]) for r in history)
    violation = max(sign*(float(r[key])-bound)/scale for r in history)
    residual = max(float(r["relative_residual"]) for r in history)
    if volume > .4+1e-9 or violation > 1e-6+1e-12 or residual > 1e-8:
        raise ValueError(f"history gate failed {volume}, {violation}, {residual}")
    field = read_density(Path(str(prefix)+".density.csv"), n, nz)
    model = LBracket(n, nz)
    density = np.array([field[tuple(origin)] for origin in model.origins])
    metrics, _, _ = model.evaluate(density, constraint["ks_parameter"], f"{mode}_principal")
    ks = float(history[-1][key])
    compliance = float(history[-1]["compliance"])
    reference_ks = metrics["ks"]
    if constraint.get("aggregation") == "conservative_maximum":
        reference_ks += sign * math.log(metrics["sample_count"]) / constraint["ks_parameter"]
        extreme = metrics["sampled_maximum" if sign > 0 else "sampled_minimum"]
        if sign*(reference_ks-extreme) < -1e-8 or sign*(extreme-bound) > 1e-6*scale:
            raise ValueError("conservative sampled stress bound failed")
    gaps = {"ks": abs(reference_ks-ks)/max(1., abs(ks)),
            "compliance": abs(metrics["compliance"]-compliance)/abs(compliance)}
    if max(gaps.values()) > 1e-6 or metrics["free_residual"] > 1e-8:
        raise ValueError(f"independent reanalysis failed {gaps}")
    return history, field, {"history_rows": len(history), "maximum_volume": volume,
        "maximum_normalized_constraint_residual": violation,
        "maximum_state_residual": residual, "final_reference": metrics,
        "relative_gaps": gaps}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="parent of mode-backend output directories")
    parser.add_argument("--require-parity", action="store_true",
                        help="fail when the trajectories exceed the parity tolerance")
    args = parser.parse_args()
    result = {}
    for mode in ("maximum", "minimum"):
        a, fa, ra = audit(args.directory / f"{mode}-serial", mode)
        b, fb, rb = audit(args.directory / f"{mode}-cuda", mode)
        if len(a) != len(b) or fa.keys() != fb.keys():
            raise ValueError("backend output shape mismatch")
        gaps = {key: max(abs(float(x[key])-float(y[key]))/max(1., abs(float(x[key])))
                         for x,y in zip(a,b)) for key in a[0]}
        density_gap = max(abs(fa[k]-fb[k]) for k in fa)
        parity = max(gaps.values()) <= 1e-6 and density_gap <= 1e-6
        result[mode] = {"serial": ra, "cuda": rb, "maximum_scaled_history_gaps": gaps,
                        "maximum_density_gap": density_gap, "trajectory_parity": parity}
    print(json.dumps(result, indent=2))
    if args.require_parity and not all(row["trajectory_parity"] for row in result.values()):
        raise SystemExit("trajectory parity failed")


if __name__ == "__main__":
    main()

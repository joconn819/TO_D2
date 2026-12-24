#!/usr/bin/env python3
"""Audit 40-update 2D principal-stress bracket runs."""
import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np

from l_bracket_stress_reference import LBracket


def audit(directory, mode, model, conservative=False, updates=40, tag="", allow_early=False,
          case_name=None):
    suffix = ("-conservative" if conservative else "") + ("-" + tag if tag else "")
    prefix = directory / (case_name or f"l-bracket-2d-{mode}-principal-{updates}{suffix}")
    def rows(suffix):
        with Path(str(prefix)+suffix).open() as stream:
            return list(csv.DictReader(stream))
    history = rows(".history.csv")
    key = f"ks_{mode}_principal_stress"
    sign = 1 if mode == "maximum" else -1
    bound = 27.7 if sign > 0 else -23.4
    shift = math.log(int(model.sample.sum())) / 2 if conservative else 0.
    bound += sign*shift
    if (not history or len(history) > updates+1 or
        (not allow_early and len(history) != updates+1) or
        [int(r["iteration"]) for r in history] != list(range(len(history)))):
        raise ValueError(f"expected {updates} updates")
    volume = max(float(r["volume_fraction"]) for r in history)
    violation = max(sign*(float(r[key])-bound)/25. for r in history)
    residual = max(float(r["relative_solve_residual"]) for r in history)
    if volume > .4+1e-9 or violation > 1e-6+1e-12 or residual > 1e-8:
        raise ValueError(f"history gate failed {volume}, {violation}, {residual}")
    centers, values = rows(".cell-centers.csv"), rows(".density.csv")
    by_index = {int(r["active_cell_index"]): float(r["density"]) for r in values}
    field = {(round(float(r["x_center"])*20-.5), round(float(r["y_center"])*20-.5)):
             by_index[int(r["active_cell_index"])] for r in centers}
    if len(field) != len(model.origins) or len(by_index) != len(field):
        raise ValueError("incomplete field")
    density = np.array([field[tuple(origin)] for origin in model.origins])
    metrics, _, _ = model.evaluate(density, measure=f"{mode}_principal")
    final = history[-1]
    if conservative:
        extreme = metrics["sampled_maximum" if sign > 0 else "sampled_minimum"]
        if sign*(extreme-bound) > 25e-6:
            raise ValueError("conservative sampled stress bound failed")
    gaps = {"ks": abs(metrics["ks"]+sign*shift-float(final[key])),
            "compliance": abs(metrics["compliance"]-float(final["compliance"]))}
    if max(gaps.values()) > 1e-5 or metrics["free_residual"] > 1e-8:
        raise ValueError(f"reference mismatch {gaps}")
    return history, field, dict(maximum_volume=volume, maximum_normalized_violation=violation,
        maximum_state_residual=residual, reference=metrics, absolute_gaps=gaps)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--require-parity", action="store_true")
    parser.add_argument("--conservative", action="store_true")
    parser.add_argument("--updates", type=int, default=40)
    parser.add_argument("--mode", choices=("maximum", "minimum"))
    parser.add_argument("--tag", default="")
    parser.add_argument("--allow-early", action="store_true")
    args = parser.parse_args()
    result = {}
    model = LBracket(20)
    for mode in ((args.mode,) if args.mode else ("maximum", "minimum")):
        a, fa, ra = audit(args.directory/f"{mode}-serial", mode, model, args.conservative, args.updates, args.tag, args.allow_early)
        b, fb, rb = audit(args.directory/f"{mode}-cuda", mode, model, args.conservative, args.updates, args.tag, args.allow_early)
        gaps = {key: max(abs(float(x[key])-float(y[key])) / max(1., abs(float(x[key])))
                         for x,y in zip(a,b)) for key in a[0]}
        density_gap = max(abs(fa[k]-fb[k]) for k in fa)
        result[mode] = dict(serial=ra, cuda=rb, compared_updates=min(len(a), len(b))-1,
                            serial_updates=len(a)-1, cuda_updates=len(b)-1,
                            maximum_scaled_history_gaps=gaps,
                            maximum_density_gap=density_gap,
                            trajectory_parity=len(a) == len(b) and max(*gaps.values(), density_gap) <= 1e-6)
    print(json.dumps(result, indent=2))
    if args.require_parity and not all(r["trajectory_parity"] for r in result.values()):
        raise SystemExit("trajectory parity failed")


if __name__ == "__main__":
    main()

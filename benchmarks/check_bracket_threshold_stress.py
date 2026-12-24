#!/usr/bin/env python3
"""Evaluate all in-budget planar bracket thresholds with independent Q1 stress solves."""
import argparse
import json
from pathlib import Path

import numpy as np

from l_bracket_stress_reference import LBracket
from l_bracket_threshold_limits import (ROOT, check_geometry, connected_mask,
                                       field_and_anchors, plane_stress)


def audit(field, case, n):
    values, anchors = field_and_anchors(field, n, 0)
    active = np.isfinite(values)
    levels = np.unique(np.append(values[active], 1.))
    budget = int(np.floor(active.sum() * .4))
    specification = json.loads(case.read_text())["constraints"][0]
    model = LBracket(n)
    results = []
    for threshold in levels[::-1]:
        if connected_mask(values, anchors, threshold) is None:
            continue
        raw = (values >= threshold) | anchors
        # The planar realization retains islands, so they count toward budget.
        if raw.sum() > budget:
            break
        row = dict(threshold=float(threshold), cells=int(raw.sum()),
                   volume_fraction=float(raw.sum()/active.sum()))
        try:
            check_geometry(values >= threshold, raw)
        except ValueError as error:
            results.append(dict(row, status="rejected", reason=str(error)))
            continue
        metrics = plane_stress(n, raw, specification, model=model)
        response = metrics["regional_response"]
        results.append(dict(row, status="valid", **metrics))
    valid = [r for r in results if r["status"] == "valid"]
    feasible = [r for r in valid if r["regional_response"]["ks_feasible"]]
    return dict(field=str(field.relative_to(ROOT)), case=str(case.relative_to(ROOT)),
                active_cells=int(active.sum()), budget_cells=budget,
                candidates=results, valid_count=len(valid), stress_feasible_count=len(feasible),
                minimum_regional_ks=min((r["regional_response"]["value"] for r in valid), default=None))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--grid", type=int, choices=(40, 80, 160), required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    n = args.grid
    base = ROOT/"docs/assets/data"
    for kind in ("normalized", "conservative"):
        if kind == "normalized":
            if n != 40:
                continue
            folder = base/"l-bracket-native-stress-normalized-20261216"/"40x40"
            case = ROOT/"cases/l-bracket-40x40-ks-stress-feasible.json"
        else:
            folder = base/"l-bracket-conservative-refinement-20261216"/f"2d-{n}"
            case = ROOT/f"cases/l-bracket-{n}x{n}-conservative-stress.json"
        result = audit(folder/"density.csv", case, n)
        args.output.mkdir(parents=True, exist_ok=True)
        (args.output/f"{kind}-{n}.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()

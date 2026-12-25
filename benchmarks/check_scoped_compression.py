#!/usr/bin/env python3
"""Run and independently verify the weight-free compression/transverse example."""
import argparse
from copy import deepcopy
import json
from pathlib import Path

import numpy as np

from check_native_ab import responses
from check_elasticity_load_scopes import check, compare, read_density_vtu
from run_elasticity_load_scopes import run

ROOT = Path(__file__).resolve().parents[1]


def variants():
    base = json.loads((ROOT/"cases/elasticity-compression-transverse-scoped-2d.json").read_text())
    yield base, "run"
    first = deepcopy(base)
    first["name"] = "compression-transverse-first"
    first["optimization"]["iterations"] = 1
    yield first, "first"
    reordered = deepcopy(first)
    reordered["name"] = "compression-transverse-reordered"
    reordered["load"]["cases"].reverse()
    reordered["constraints"].reverse()
    yield reordered, "first"
    weighted = deepcopy(first)
    weighted["name"] = "compression-transverse-weighted-control"
    for load, weight in zip(weighted["load"]["cases"], (.9, .1), strict=True):
        load["weight"] = weight
    yield weighted, "first"
    for index, name, bound in ((0, "transverse", 300.), (1, "compression", 1.3)):
        relaxed = deepcopy(first)
        relaxed["name"] = "compression-transverse-relaxed-" + name
        relaxed["constraints"][index].update(upper_bound=bound, scale=bound)
        yield relaxed, "first"


def verify(directory):
    reports, fields = {}, {}
    for case, mode in variants():
        name = case["name"]
        if json.loads((directory/f"{name}.json").read_text()) != case:
            raise ValueError("fixture changed")
        reports[name] = check(case, directory, mode == "first", response_fn=responses)
        fields[name] = read_density_vtu(directory/f"{name}.vtu", case)
    reference = fields["compression-transverse-first"]
    for name in ("compression-transverse-reordered", "compression-transverse-weighted-control"):
        gap = float(np.max(np.abs(fields[name]-reference)))
        if gap > 1e-7:
            raise ValueError(f"named responses changed with ordering or weights: {gap}")
        reports[name]["density_control_gap"] = gap
    for kind in ("transverse", "compression"):
        name = "compression-transverse-relaxed-" + kind
        gap = float(np.max(np.abs(fields[name]-reference)))
        if gap < 1e-4:
            raise ValueError(f"relaxing {kind} did not affect the first update: {gap}")
        reports[name]["density_control_gap"] = gap
    return reports


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--run", choices=("serial", "cuda"))
    parser.add_argument("--compare", type=Path)
    args = parser.parse_args()
    if args.compare:
        report = compare(args.directory, args.compare, variants)
        if any(max(row.values()) > 1e-8 for row in report.values()):
            raise ValueError(f"backend mismatch: {report}")
        print(json.dumps(report, indent=2))
        raise SystemExit(0)
    if args.run:
        run(args.directory, args.run, ROOT/f"build/repo-{args.run}/projection-bin/topd2", variants)
    report = verify(args.directory)
    (args.directory/"checks.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(json.dumps({name: {k: r[k] for k in ("max_relative_error", "residuals")}
                      for name, r in report.items()}, indent=2))

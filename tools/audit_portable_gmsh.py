#!/usr/bin/env python3
"""Audit the two case-runner outputs for the portable Gmsh bracket smoke test."""
import argparse
import csv
import json
import math
from pathlib import Path

NAME = "l-bracket-20x20-portable-ks-stress"


def read_rows(directory, suffix):
    with (directory / f"{NAME}.{suffix}.csv").open(newline="") as stream:
        return list(csv.DictReader(stream))


def audit(serial, cuda):
    histories = [read_rows(path, "history") for path in (serial, cuda)]
    fields = [read_rows(path, "density") for path in (serial, cuda)]
    if any(len(rows) != 3 for rows in histories) or any(len(rows) != 256 for rows in fields):
        raise ValueError("unexpected history or density size")
    gaps = {"compliance": 0., "stress": 0., "density": 0., "residual": 0.}
    for i, (a, b) in enumerate(zip(*histories)):
        for row in (a, b):
            values = [float(value) for value in row.values()]
            if not all(math.isfinite(value) for value in values):
                raise ValueError("nonfinite history")
            if int(row["iteration"]) != i or float(row["volume_fraction"]) > .40000001:
                raise ValueError("iteration or volume gate failed")
            if float(row["ks_von_mises_stress"]) > 32.71891177986164:
                raise ValueError("stress gate failed")
            gaps["residual"] = max(gaps["residual"], float(row["relative_solve_residual"]))
        for key, column in (("compliance", "compliance"), ("stress", "ks_von_mises_stress")):
            av, bv = float(a[column]), float(b[column])
            gaps[key] = max(gaps[key], abs(av-bv) / max(1., abs(av)))
    for i, (a, b) in enumerate(zip(*fields)):
        if int(a["active_cell_index"]) != i or int(b["active_cell_index"]) != i:
            raise ValueError("density ordering mismatch")
        av, bv = float(a["density"]), float(b["density"])
        if not all(math.isfinite(v) and 0. <= v <= 1. for v in (av, bv)):
            raise ValueError("invalid density")
        gaps["density"] = max(gaps["density"], abs(av-bv))
    if max(gaps[k] for k in ("compliance", "stress", "density")) > 1e-6 or gaps["residual"] > 1e-10:
        raise ValueError(f"parity gate failed: {gaps}")
    return gaps


def audit_3d(serial, cuda):
    name = "l-bracket-3d-portable-ks-stress"
    def rows(directory, suffix):
        with (directory / f"{name}.{suffix}.csv").open(newline="") as stream:
            return list(csv.DictReader(stream))
    histories = [rows(path, "history") for path in (serial, cuda)]
    fields = [rows(path, "density") for path in (serial, cuda)]
    if any(len(r) != 3 for r in histories) or any(len(r) != 512 for r in fields):
        raise ValueError("unexpected 3D history or density size")
    gaps = {"compliance": 0., "stress": 0., "density": 0., "residual": 0.}
    for i, (a, b) in enumerate(zip(*histories)):
        for row in (a, b):
            if not all(math.isfinite(float(v)) for v in row.values()):
                raise ValueError("nonfinite 3D history")
            if (int(row["iteration"]) != i or float(row["volume_fraction"]) > .40000001
                    or float(row["ks_von_mises_stress"]) > 174.23948949152148):
                raise ValueError("3D constraint gate failed")
            gaps["residual"] = max(gaps["residual"], float(row["relative_residual"]))
        for key, column in (("compliance", "compliance"), ("stress", "ks_von_mises_stress")):
            av, bv = float(a[column]), float(b[column])
            gaps[key] = max(gaps[key], abs(av-bv)/max(1., abs(av)))
    for a, b in zip(*fields):
        if any(a[k] != b[k] for k in ("x", "y", "z")):
            raise ValueError("3D density ordering mismatch")
        av, bv = float(a["density"]), float(b["density"])
        if not all(math.isfinite(v) and 0. <= v <= 1. for v in (av, bv)):
            raise ValueError("invalid 3D density")
        gaps["density"] = max(gaps["density"], abs(av-bv))
    if max(gaps[k] for k in ("compliance", "stress", "density")) > 1e-6 or gaps["residual"] > 1e-10:
        raise ValueError(f"3D parity gate failed: {gaps}")
    return gaps


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("serial", type=Path)
    parser.add_argument("cuda", type=Path)
    parser.add_argument("--dimension", type=int, choices=(2, 3), default=2)
    args = parser.parse_args()
    check = audit if args.dimension == 2 else audit_3d
    print(json.dumps(check(args.serial, args.cuda), indent=2, sort_keys=True))

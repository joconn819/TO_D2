#!/usr/bin/env python3
"""Check matching portable heat case-runner histories and design fields."""
import argparse
import csv
import json
import math
from pathlib import Path


def read_rows(directory, name, suffix):
    with (directory / f"{name}{suffix}.csv").open(newline="") as stream:
        return list(csv.DictReader(stream))


def audit(serial, cuda, name, cells, updates, volume):
    histories = [read_rows(path, name, "") for path in (serial, cuda)]
    designs = [read_rows(path, name, ".design") for path in (serial, cuda)]
    solves = [read_rows(path, name, ".linear-solves") for path in (serial, cuda)]
    if any(len(rows) != updates + 1 for rows in histories):
        raise ValueError("unexpected history length")
    if any(len(rows) != cells for rows in designs):
        raise ValueError("unexpected design length")
    if any(not rows for rows in solves):
        raise ValueError("missing solve diagnostics")
    gaps = {"objective": 0., "design": 0., "residual": 0.}
    for i, (a, b) in enumerate(zip(*histories)):
        for row in (a, b):
            if int(row["iteration"]) != i or not all(
                    math.isfinite(float(row[key])) for key in
                    ("objective", "volume_fraction", "max_design_change", "gray_fraction")):
                raise ValueError("invalid history")
            if float(row["volume_fraction"]) > volume + 1e-8:
                raise ValueError("volume bound failed")
        av, bv = float(a["objective"]), float(b["objective"])
        gaps["objective"] = max(gaps["objective"], abs(av-bv)/max(1., abs(av)))
    for i, (a, b) in enumerate(zip(*designs)):
        if any(int(row["active_design_index"]) != i for row in (a, b)):
            raise ValueError("design ordering mismatch")
        av, bv = float(a["design_value"]), float(b["design_value"])
        if not all(math.isfinite(v) and 0. <= v <= 1. for v in (av, bv)):
            raise ValueError("invalid design")
        gaps["design"] = max(gaps["design"], abs(av-bv))
    for rows in solves:
        for row in rows:
            residual = float(row["relative_true_residual"])
            if not math.isfinite(residual) or residual < 0:
                raise ValueError("invalid residual")
            gaps["residual"] = max(gaps["residual"], residual)
    if max(gaps["objective"], gaps["design"]) > 1e-6 or gaps["residual"] > 1e-10:
        raise ValueError(f"parity gate failed: {gaps}")
    return gaps


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("serial", type=Path)
    parser.add_argument("cuda", type=Path)
    parser.add_argument("name")
    parser.add_argument("--cells", required=True, type=int)
    parser.add_argument("--updates", required=True, type=int)
    parser.add_argument("--volume", required=True, type=float)
    args = parser.parse_args()
    print(json.dumps(audit(args.serial, args.cuda, args.name, args.cells,
                           args.updates, args.volume), indent=2, sort_keys=True))

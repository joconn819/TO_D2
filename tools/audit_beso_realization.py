#!/usr/bin/env python3
"""Audit a thresholded BESO profile and its independent solid reanalysis."""
import argparse
import json
import math
from pathlib import Path

from render_beso_quality_screen import topology_metrics


def audit(profile, realization, reanalysis, target_volume):
    mask = profile["mask"]
    if not mask or not mask[0] or not math.isfinite(target_volume) or not 0 < target_volume <= 1:
        raise ValueError("profile and target volume must be nonempty and valid")
    ny, nx = len(mask), len(mask[0])
    if any(len(row) != nx or any(v not in (0, 1) for v in row) for row in mask):
        raise ValueError("profile must contain a rectangular binary mask")
    count = sum(map(sum, mask))
    checkerboards = sum(
        mask[y][x] == mask[y + 1][x + 1]
        and mask[y][x + 1] == mask[y + 1][x]
        and mask[y][x] != mask[y][x + 1]
        for y in range(ny - 1) for x in range(nx - 1)
    )
    attachments = {
        item["name"]: all(0 <= x < nx and 0 <= y < ny and mask[y][x]
                          for x, y in item["cells"])
        for item in profile["attachments"]
    }
    topology = topology_metrics(mask)
    geometry = realization["validation"]
    checks = {
        "cell_counts_match": count == profile["retained_cells"] == reanalysis["retained_cells"],
        "volume_within_one_cell": abs(count / (nx * ny) - target_volume) <= 1 / (nx * ny),
        "one_component": topology["four_neighbor_components"] == 1,
        "no_checkerboards": checkerboards == 0,
        "attachments_retained": bool(attachments) and all(attachments.values()),
        "valid_geometry": all(geometry[k] for k in (
            "watertight", "consistently_oriented", "positive_volume")),
        "volume_consistent": 0 <= geometry["volume_relative_error"] <= 0.001,
        "solid_residual": 0 <= reanalysis["relative_free_residual"] <= 1e-8,
        "solid_force_balance": 0 <= reanalysis["relative_vertical_force_imbalance"] <= 1e-8,
    }
    return {"dimensions": [nx, ny], "retained_cells": count,
            "checkerboards": checkerboards, "attachments": attachments,
            "topology": topology, "solid_reanalysis": reanalysis,
            "geometry_validation": geometry, "checks": checks,
            "passed": all(checks.values())}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("profile", type=Path)
    parser.add_argument("realization", type=Path)
    parser.add_argument("reanalysis", type=Path)
    parser.add_argument("--target-volume", type=float, default=0.4)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = audit(*(json.loads(p.read_text()) for p in (
        args.profile, args.realization, args.reanalysis)), args.target_volume)
    output = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.write_text(output)
    else:
        print(output, end="")
    return 0 if result["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())

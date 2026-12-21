#!/usr/bin/env python3
"""Compare accepted production heat scale runs on Serial and CUDA."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "realization"))
from density_input import read_vtu_density
from density_grid_3d import read_vtu_density_3d


def read(directory):
    record = json.loads((directory / "execution.json").read_text())
    if not record["accepted"]:
        raise ValueError(f"failed run {directory}")
    case = json.loads((directory / "case.json").read_text())
    output = directory / "outputs"
    def rows(suffix):
        with (output / f"{case['name']}{suffix}.csv").open(newline="") as stream:
            return list(csv.DictReader(stream))
    if record.get("physics", "heat") == "elasticity":
        path = output / f"{case['name']}.vtu"
        grid = (read_vtu_density(path) if record["dimension"] == 2
                else read_vtu_density_3d(path))
        planes = (grid.density,) if record["dimension"] == 2 else grid.density
        design = [{"active_design_index": str(i), "design_value": str(value)}
                  for i, value in enumerate(v for plane in planes for row in plane for v in row)]
    else:
        design = rows(".design")
    return record, rows(""), design


def compare(serial, cuda):
    sr, sh, sd = read(serial)
    cr, ch, cd = read(cuda)
    if (sr["backend"] != "serial" or cr["backend"] != "cuda" or
            any(sr[k] != cr[k] for k in ("dimension", "updates", "source_sha256")) or
            sr.get("physics", "heat") != cr.get("physics", "heat") or
            len(sh) != len(ch) or len(sd) != len(cd) or not sd):
        raise ValueError("incompatible runs")
    objective = design = 0.
    for a, b in zip(sh, ch):
        if a["iteration"] != b["iteration"]:
            raise ValueError("history ordering mismatch")
        metric = "objective" if "objective" in a else "compliance"
        x, y = float(a[metric]), float(b[metric])
        if not math.isfinite(x) or not math.isfinite(y):
            raise ValueError("nonfinite objective")
        objective = max(objective, abs(x-y)/max(1., abs(x)))
    for a, b in zip(sd, cd):
        if a["active_design_index"] != b["active_design_index"]:
            raise ValueError("design ordering mismatch")
        x, y = float(a["design_value"]), float(b["design_value"])
        if not all(math.isfinite(v) and 0 <= v <= 1 for v in (x, y)):
            raise ValueError("invalid design")
        design = max(design, abs(x-y))
    return dict(physics=sr.get("physics", "heat"),
                dimension=sr["dimension"], updates=sr["updates"],
                maximum_objective_relative_gap=objective,
                maximum_design_absolute_gap=design, tolerance=1e-4,
                field=("physical_density" if sr.get("physics") == "elasticity" else "raw_design"),
                passed=objective <= 1e-4 and design <= 1e-4)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("serial", type=Path)
    p.add_argument("cuda", type=Path)
    p.add_argument("--output", type=Path)
    a = p.parse_args()
    result = compare(a.serial, a.cuda)
    text = json.dumps(result, indent=2) + "\n"
    if a.output:
        a.output.write_text(text)
    print(text, end="")
    if not result["passed"]:
        raise SystemExit(1)

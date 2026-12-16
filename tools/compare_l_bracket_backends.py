#!/usr/bin/env python3
"""Compare matched 2D Gmsh L-bracket design backend histories and fields."""
import argparse
import csv
import json
import math
from pathlib import Path

from compare_l_bracket_stress_2d import read_field, audit_history


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--serial", type=Path, required=True)
    p.add_argument("--cuda", type=Path, required=True)
    p.add_argument("--grid", type=int, required=True)
    a = p.parse_args()
    histories = []
    for directory in (a.serial, a.cuda):
        audit_history(directory)
        with (directory/"history.csv").open() as f:
            histories.append(list(csv.DictReader(f)))
    if len(histories[0]) != len(histories[1]):
        raise SystemExit("history lengths differ")
    gaps = {}
    for key in ("compliance", "ks_von_mises_stress"):
        gaps[key] = max(abs(float(x[key])-float(y[key]))/max(abs(float(x[key])), 1e-30)
                        for x, y in zip(*histories))
    gaps["volume_absolute"] = max(abs(float(x["volume_fraction"])-float(y["volume_fraction"]))
                                  for x, y in zip(*histories))
    fields = [read_field(d, a.grid) for d in (a.serial, a.cuda)]
    gaps["density_maximum_absolute"] = max(abs(v-fields[1][k]) for k, v in fields[0].items())
    passed = (all(math.isfinite(v) for v in gaps.values()) and
              gaps["compliance"] <= 1e-4 and gaps["ks_von_mises_stress"] <= 1e-4 and
              gaps["volume_absolute"] <= 1e-6 and gaps["density_maximum_absolute"] <= 1e-4)
    print(json.dumps(dict(states=len(histories[0]), grid=a.grid, gaps=gaps, passed=passed), indent=2))
    if not passed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()

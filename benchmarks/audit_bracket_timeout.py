#!/usr/bin/env python3
"""Check the available history of a timed-out warm-start bracket probe."""
import argparse
import csv
import json
import math
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("progress", type=Path)
    args = parser.parse_args()
    case = json.loads(args.case.read_text())
    constraint = case["constraints"][0]
    minimum = constraint["type"] == "ks_minimum_principal_stress"
    sign = -1 if minimum else 1
    bound = constraint["lower_bound" if minimum else "upper_bound"]
    key = "ks_minimum_principal_stress" if minimum else "ks_maximum_principal_stress"
    with args.progress.open() as stream:
        rows = list(csv.DictReader(stream))
    if not rows or [int(r["iteration"]) for r in rows] != list(range(len(rows))):
        raise ValueError("missing or noncontiguous progress")
    if len(rows) > case["optimization"]["iterations"] + 1:
        raise ValueError("progress exceeds requested budget")
    for row in rows:
        if not all(math.isfinite(float(x)) for x in row.values()):
            raise ValueError("nonfinite progress")
        if (float(row["volume_fraction"]) > case["optimization"]["volume_fraction"] + 1e-9 or
            sign*(float(row[key])-bound) > 1e-6*constraint["scale"] + 1e-9 or
            float(row["relative_residual"]) > 1e-8):
            raise ValueError("progress feasibility or residual failed")
    print(json.dumps(dict(last_update=int(rows[-1]["iteration"]),
                          requested_updates=case["optimization"]["iterations"],
                          last_compliance=float(rows[-1]["compliance"]),
                          final_field_available=False), indent=2))


if __name__ == "__main__":
    main()

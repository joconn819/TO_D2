#!/usr/bin/env python3
"""Compare Serial and CUDA implicit elasticity design updates."""
import argparse
import csv
import json
import math
from pathlib import Path


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("serial", type=Path)
    parser.add_argument("cuda", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    gaps = {}
    counts = {}
    for filename, key, fields in (
        ("history.csv", "iteration", ("compliance", "volume", "change", "residual")),
        ("density.csv", "background_cell", ("area", "design", "physical")),
    ):
        a, b = (read(p / filename) for p in (args.serial, args.cuda))
        if not a or len(a) != len(b) or any(x[key] != y[key] for x, y in zip(a, b)):
            raise SystemExit(f"{filename}: row identities differ")
        counts[filename] = len(a)
        for field in fields:
            differences = [abs(float(x[field]) - float(y[field])) for x, y in zip(a, b)]
            if not all(math.isfinite(v) for v in differences):
                raise SystemExit(f"{filename}: nonfinite {field}")
            gaps[field] = max(differences)
    result = dict(rows=counts, maximum_absolute_gaps=gaps, tolerance=1e-8,
                  passed=all(v <= 1e-8 for v in gaps.values()))
    content = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(content)
    print(content, end="")
    return 0 if result["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())

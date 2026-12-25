#!/usr/bin/env python3
"""Compare separate-load 3D results before and after sharing the stress state."""
import argparse
import csv
import json
from pathlib import Path


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def compare(first, second, name):
    result = {}
    for suffix in (".csv", ".design.csv", ".response-constraints.csv"):
        a, b = rows(first / (name + suffix)), rows(second / (name + suffix))
        if len(a) != len(b) or not a:
            raise ValueError(f"incompatible rows for {suffix}")
        gap = 0.
        for x, y in zip(a, b):
            if x.keys() != y.keys():
                raise ValueError(f"incompatible columns for {suffix}")
            for key in x:
                try:
                    delta = abs(float(x[key]) - float(y[key]))
                except ValueError:
                    if x[key] != y[key]:
                        raise ValueError(f"incompatible {key}")
                else:
                    if not delta < 1e-8:
                        raise ValueError(f"excessive {key} difference {delta}")
                    gap = max(gap, delta)
        result[suffix] = gap
    for label, folder in (("before", first), ("after", second)):
        result[label + "_state_solves"] = len(rows(folder / (name + ".linear-solves.csv")))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", type=Path)
    parser.add_argument("second", type=Path)
    parser.add_argument("--name", default="elasticity-scoped-stress-displacement-3d")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(compare(args.first, args.second, args.name), indent=2) + "\n")

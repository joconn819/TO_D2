#!/usr/bin/env python3
"""Compare repeated maximum-principal bracket runs within each backend."""
import argparse
import csv
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from compare_l_bracket_stress_3d import read_density


def compare(first, second):
    def history(directory):
        with next(directory.glob("*.history.csv")).open() as stream:
            return list(csv.DictReader(stream))
    a, b = history(first), history(second)
    if not a or len(a) != len(b) or a[0].keys() != b[0].keys():
        raise ValueError("incompatible histories")
    gaps = {key: max(abs(float(x[key])-float(y[key])) / max(1., abs(float(x[key])))
                     for x,y in zip(a,b)) for key in a[0]}
    first_gap = next((i for i,(x,y) in enumerate(zip(a,b))
                      if abs(float(x["compliance"])-float(y["compliance"])) /
                      abs(float(x["compliance"])) > 1e-6), None)
    fields = [read_density(next(p.glob("*.density.csv")), 20, 2) for p in (first, second)]
    return {"maximum_scaled_history_gaps": gaps, "first_compliance_gap_over_1e_6": first_gap,
            "maximum_density_gap": max(abs(fields[0][k]-fields[1][k]) for k in fields[0])}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("repeat", type=Path)
    args = parser.parse_args()
    print(json.dumps({backend: compare(args.original/f"maximum-{backend}",
                                        args.repeat/f"maximum-{backend}")
                      for backend in ("serial", "cuda")}, indent=2))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Check a matched uninterrupted and resumed large-grid optimization."""

import argparse
import csv
import json
import math
from pathlib import Path


def compare(off, resumed):
    first = json.loads((off / "scale-manifest.json").read_text())
    second = json.loads((resumed / "scale-manifest.json").read_text())
    if (first["status"] != "completed" or second["status"] != "completed" or
            first["protocol"]["restart_checkpoint"]["enabled"] or
            not second["protocol"]["restart_checkpoint"]["resumed"]):
        raise ValueError("expected completed checkpoint-off and resumed manifests")
    if first["case"]["name"] != second["case"]["name"]:
        raise ValueError("case names differ")
    name = first["case"]["name"]
    for suffix in (".csv", ".optimization.json"):
        if (off / (name + suffix)).read_bytes() != (resumed / (name + suffix)).read_bytes():
            raise ValueError(f"{suffix} differs")
    with (off / (name + ".linear-solves.csv")).open(newline="") as stream:
        left = list(csv.DictReader(stream))
    with (resumed / (name + ".linear-solves.csv")).open(newline="") as stream:
        right = list(csv.DictReader(stream))
    if len(left) != len(right):
        raise ValueError("solver trace lengths differ")
    timing = {"preconditioner_setup_seconds", "preconditioner_apply_seconds"}
    for a, b in zip(left, right):
        if a.keys() != b.keys():
            raise ValueError("solver trace columns differ")
        for key in a.keys() - timing:
            if a[key] == b[key]:
                continue
            try:
                equal = math.isclose(float(a[key]), float(b[key]), rel_tol=1e-10, abs_tol=1e-12)
            except ValueError:
                equal = False
            if not equal:
                raise ValueError(f"solver trace differs in {key}: {a[key]} vs {b[key]}")
    return {"history_byte_identical": True, "summary_byte_identical": True,
            "solver_rows_matching": len(left), "timing_fields_compared": False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("off", type=Path)
    parser.add_argument("resumed", type=Path)
    args = parser.parse_args()
    print(json.dumps(compare(args.off, args.resumed), indent=2))


if __name__ == "__main__":
    main()

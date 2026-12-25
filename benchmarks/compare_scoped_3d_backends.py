#!/usr/bin/env python3
"""Compare archived scoped 3D Serial and CUDA runs."""
import argparse
import csv
import json
from pathlib import Path


def compare(root):
    report = {}
    for subdir, name in (("", "elasticity-scoped-stress-displacement-3d"),
                         ("tight", "elasticity-scoped-stress-displacement-tight-3d")):
        def prefix(backend):
            return root/backend/subdir/name
        def design(backend):
            with Path(str(prefix(backend))+".design.csv").open() as stream:
                return [float(row["design_value"]) for row in csv.DictReader(stream)]
        def summary(backend):
            return json.loads(Path(str(prefix(backend))+".optimization.json").read_text())
        a, b = summary("serial"), summary("cuda")
        gap = max(abs(x-y) for x, y in zip(design("serial"), design("cuda"), strict=True))
        objective_gap = abs(a["final_objective"]-b["final_objective"])/max(1., abs(a["final_objective"]))
        constraint_gap = max(abs(x["final"]-y["final"])/max(1., abs(x["final"]))
                             for x, y in zip(a["response_constraints"], b["response_constraints"], strict=True))
        if max(gap, objective_gap, constraint_gap) > 1e-6:
            raise ValueError("backend parity failed")
        report[name] = dict(maximum_raw_design_difference=gap,
                            objective_relative_difference=objective_gap,
                            maximum_constraint_relative_difference=constraint_gap)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    print(json.dumps(compare(parser.parse_args().directory), indent=2))

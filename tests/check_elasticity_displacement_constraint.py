#!/usr/bin/env python3
"""Check the constrained elasticity case summary and adjoint solve trace."""

import csv
import json
import math
import sys
from pathlib import Path


def main(prefix):
    prefix = Path(prefix)
    summary = json.loads(Path(str(prefix) + ".optimization.json").read_text())
    case = json.loads(Path(str(prefix) + ".resolved.json").read_text())
    assert case["physics"] == "elasticity"
    assert case["optimizer"] == "MMA"
    assert case["optimization"]["design_filter"] == "two_field_density"
    assert len(case["constraints"]) == 1
    assert case["constraints"][0]["type"] == "displacement_projection"
    assert summary["final_objective"] < summary["initial_objective"]
    constraint = summary["response_constraints"][0]
    assert constraint["type"] == "displacement_projection"
    assert math.isfinite(constraint["initial"])
    assert math.isfinite(constraint["final"])
    assert constraint["initial"] > constraint["upper_bound"]
    assert constraint["final"] <= constraint["upper_bound"] + 1e-8
    assert constraint["normalized_final_residual"] <= 1e-8
    with Path(str(prefix) + ".csv").open(newline="") as stream:
        history = list(csv.DictReader(stream))
    assert history and "displacement_projection" in history[0]
    assert history[-1]["displacement_projection"]
    with Path(str(prefix) + ".linear-solves.csv").open(newline="") as stream:
        solves = list(csv.DictReader(stream))
    assert any(row["solve_role"] == "adjoint_for_displacement_projection"
               for row in solves)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(
            "usage: check_elasticity_displacement_constraint.py PREFIX"
        )
    main(sys.argv[1])

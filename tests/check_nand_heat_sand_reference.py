#!/usr/bin/env python3
"""Validate the matched NAND/OC side of the bounded heat comparison."""

import csv
import json
import sys
from pathlib import Path


def main(prefix):
    prefix = Path(prefix)
    summary = json.loads(Path(str(prefix) + ".optimization.json").read_text())
    assert summary["physics"] == "heat"
    assert summary["formulation"] == "NAND"
    assert summary["stop_reason"] == "change_tolerance"
    assert summary["iterations"] == 35
    assert summary["optimization_dofs"] == 45
    assert summary["initial_objective"] > summary["final_objective"]
    assert abs(summary["final_objective"] - 11.182961306728185) < 1e-8
    assert abs(summary["volume_fraction"] - 0.4) < 1e-10
    with Path(str(prefix) + ".linear-solves.csv").open() as stream:
        residuals = [float(row["relative_true_residual"])
                     for row in csv.DictReader(stream)]
    assert residuals and max(residuals) < 2e-14
    assert Path(str(prefix) + ".vtu").is_file()
    assert Path(str(prefix) + ".csv").is_file()


if __name__ == "__main__":
    main(sys.argv[1])

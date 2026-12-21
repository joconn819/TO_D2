#!/usr/bin/env python3
"""Check exported pilot designs against the independent Q1 state."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np

from multiload_cantilever_reference import solve_load_case
from worst_case_elasticity_2d import filter_matrix

ROOT = Path(__file__).resolve().parents[1]


def check(prefix):
    case = json.loads((ROOT / "cases/elasticity-domain-regions-2d.json").read_text())
    case["mesh"].update(nx=16, ny=8)
    case["optimization"]["filter_radius"] = .35
    report = json.loads(Path(str(prefix)+".optimization.json").read_text())
    with Path(str(prefix)+".design.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    assert [int(row["cell_index"]) for row in rows] == list(range(128))
    design = np.array([float(row["design"]) for row in rows])
    density = np.array([float(row["physical_density"]) for row in rows]).reshape(8,16)
    w, _ = filter_matrix(case)
    assert np.max(abs(w @ design - density.ravel())) < 1e-12
    assert design.min() >= .001-1e-10 and design.max() <= 1+1e-10
    independent = solve_load_case(case, case["load"], density)["compliance"]
    gap = abs(independent-report["final_compliance"]) / independent
    assert gap < 1e-10 and abs(density.mean()-.4) < 1e-8
    assert report["qualified"]
    return {"compliance_relative_gap": gap, "physical_volume_fraction": float(density.mean()),
            "projected_stationarity": report["projected_stationarity"]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prefix", type=Path)
    print(json.dumps(check(parser.parse_args().prefix), indent=2))

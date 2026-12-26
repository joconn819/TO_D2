#!/usr/bin/env python3
"""Reconcile current Stage 2.C.3 qualification evidence with historical screens."""
import argparse
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "docs/assets/data"


def read(relative):
    return json.loads((DATA / relative).read_text())


def audit():
    checks = {}
    for name, path in (
        ("elasticity_2d", "canonical-quasi-audit-20261225/independent-audit.json"),
        ("heat_2d", "canonical-heat-audit-20261225/independent-audit.json"),
    ):
        record = read(path)
        passed = (record["stop_reason"] == "change_tolerance" and
                  record["last_change"] <= .01 and
                  record["projected_stationarity"] <= .01 and
                  abs(record["volume"]-.4) <= 1e-8 and
                  record["relative_gap"] <= 1e-8 and record["free_residual"] <= 1e-8)
        checks[name] = dict(passed=passed, evidence=path, updates=record["updates"],
                            stationarity=record["projected_stationarity"])
    path = "unbudgeted-qualification-20261225/spectral-audit.json"
    record = read(path)
    checks["elasticity_3d_spectral"] = dict(
        passed=(record["stop_reason"] == "change_tolerance" and
                record["stationarity"] <= .01 and record["complementarity"] <= .01 and
                record["positive_constraint_residual"] <= 1e-8 and
                record["objective_relative_error"] <= 1e-8 and
                record["state_relative_residual"] <= 1e-8),
        evidence=path, updates=record["iterations"], stationarity=record["stationarity"],
        initialization="transferred design")
    path = "true-residual-20261225/cg-linear-solves.csv"
    with (DATA / path).open() as stream:
        solves = list(csv.DictReader(stream))
    residual = max(float(row["relative_true_residual"]) for row in solves)
    summary = read("true-residual-20261225/cg-optimization.json")
    checks["plain_cg_2d_matched"] = dict(
        passed=bool(solves) and residual <= 5e-9 and abs(summary["volume_fraction"]-.4) <= 1e-8
               and summary["iterations"] == 20,
        evidence=path, maximum_true_residual=residual,
        maximum_iterations=max(int(row["iterations"]) for row in solves),
        scope="20-update comparison")
    # The stress-stack cases retain their own settings and require their own
    # convergence evidence. Default-stack passes cannot qualify them.
    historical = read("c3-convergence-extended-20261216/summary.json")["runs"]
    open_cases = {}
    for name, result in historical.items():
        if "2d-stress" in name:
            row = result.get("last_history_row")
            if row:
                open_cases[name] = dict(stop_reason=result["measurements"]["stop_reason"]
                                       if "measurements" in result else "iteration_limit",
                                       last_change=float(row["max_design_change"]))
    return dict(checks=checks, open_stress_cases=open_cases,
                qualification_complete=all(c["passed"] for c in checks.values()) and not open_cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(audit(), indent=2, sort_keys=True)+"\n")

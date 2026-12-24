#!/usr/bin/env python3
"""Validate the bounded, converged CPU heat SAND case."""

import csv
import json
import math
import sys
from pathlib import Path


def main(prefix):
    prefix = Path(prefix)
    summary = json.loads(Path(str(prefix) + ".optimization.json").read_text())
    assert summary["physics"] == "heat"
    assert summary["formulation"] == "SAND"
    assert summary["stop_reason"] == "feasible_and_stationary"
    # Host compilation through nvcc can follow a different SQP trajectory.
    # Check the configured budget and solution quality across build modes.
    assert 0 < summary["iterations"] <= 2000
    assert summary["optimization_dofs"] == 77
    assert summary["initial_objective"] > summary["final_objective"]
    assert 0.0 < summary["final_objective"] <= 10.7
    assert abs(summary["volume_fraction"] - 0.4) < 1e-10
    diagnostics = summary["sand_diagnostics"]
    for key in (
        "pde_residual_inf", "independent_state_gap_inf",
        "projected_stationarity", "last_line_search_alpha",
        "last_qp_model_directional_derivative",
    ):
        assert math.isfinite(diagnostics[key]), key
    assert diagnostics["pde_residual_inf"] < 1e-10
    assert diagnostics["independent_state_gap_inf"] < 1e-10
    assert diagnostics["projected_stationarity"] <= 1e-6
    assert diagnostics["kkt_converged"] is True
    assert diagnostics["equality_restoration_calls"] > 0
    assert diagnostics["line_search_backtracks"] > 0
    assert diagnostics["trust_region_capped_steps"] > 0
    assert diagnostics["variables"] == 77
    assert diagnostics["equalities"] == 45
    assert diagnostics["maximum_kkt_dimension"] >= 122
    assert diagnostics["qp_solves"] >= summary["iterations"]
    assert diagnostics["estimated_dense_numeric_bytes"] > 0
    for key in (
        "equality_jacobian_seconds", "qp_solve_seconds",
        "feasibility_restoration_seconds",
    ):
        assert math.isfinite(diagnostics[key]) and diagnostics[key] >= 0.0, key
    assert diagnostics["qp_solve_seconds"] > 0.0
    assert diagnostics["feasibility_restoration_seconds"] > 0.0
    assert Path(str(prefix) + ".vtu").is_file()
    assert Path(str(prefix) + ".csv").is_file()


if __name__ == "__main__":
    main(sys.argv[1])

#!/usr/bin/env python3
"""Validate the elasticity SAND KS stress-constraint integration run."""

import json
import math
import sys
from pathlib import Path


def main(prefix):
    prefix = Path(prefix)
    summary_path = Path(str(prefix) + ".optimization.json")
    resolved_path = Path(str(prefix) + ".resolved.json")
    assert summary_path.is_file() and resolved_path.is_file()
    summary = json.loads(summary_path.read_text())
    resolved = json.loads(resolved_path.read_text())
    assert summary["physics"] == "elasticity"
    assert summary["formulation"] == "SAND"
    assert resolved["optimizer"] == "SAND_SQP"
    assert resolved["constraints"][0]["type"] == "ks_maximum_von_mises_stress"
    assert summary["volume_fraction"] <= 0.4 + 1e-7
    constraints = summary["response_constraints"]
    assert len(constraints) == 1
    response = constraints[0]
    assert math.isfinite(response["initial"])
    assert math.isfinite(response["final"])
    assert response["initial"] > 0.0
    assert response["upper_bound"] == 1.75
    assert response["normalized_final_residual"] <= 1e-6
    assert abs(response["independent_state_reanalysis_relative_gap"]) < 1e-8
    diagnostics = summary["sand_diagnostics"]
    assert diagnostics["pde_residual_inf"] < 1e-8
    trace = diagnostics["iteration_trace"]
    assert len(trace) == summary["iterations"] + 1
    assert max(row["active_inequalities"] for row in trace) <= 2
    assert summary["stop_reason"] == "feasible_and_stationary"
    assert 0 < summary["iterations"] < resolved["optimization"]["iterations"]
    assert diagnostics["kkt_converged"] is True
    assert diagnostics["projected_stationarity"] < 1e-6
    assert any(row["accepted"] and row["line_search_trials"] > 0 for row in trace)
    assert any(row["active_bounds"] > 0 for row in trace)
    assert all(
        math.isfinite(row[key])
        for row in trace
        for key in (
            "objective",
            "scaled_feasibility_l1",
            "projected_stationarity",
            "normalized_lagrangian_gradient",
            "normalized_dual_violation",
            "kkt_regularization",
            "hessian_max_abs_entry",
            "qp_step_norm",
            "qp_model_directional_derivative",
            "accepted_alpha",
            "actual_step_norm",
            "actual_directional_derivative",
            "accepted_objective_change",
            "accepted_feasibility_l1",
            "last_trial_alpha",
            "last_trial_actual_step_norm",
            "last_trial_directional_derivative",
            "last_trial_objective_change",
            "last_trial_feasibility_l1",
        )
    )
    assert Path(str(prefix) + ".vtu").is_file()
    assert Path(str(prefix) + ".csv").is_file()


if __name__ == "__main__":
    main(sys.argv[1])

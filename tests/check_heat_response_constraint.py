#!/usr/bin/env python3
"""Check constrained heat case feasibility and optional backend parity."""

import json
import math
import sys
from pathlib import Path


def read_run(prefix):
    prefix = Path(prefix)
    summary = json.loads(Path(str(prefix) + ".optimization.json").read_text())
    resolved = json.loads(Path(str(prefix) + ".resolved.json").read_text())
    assert resolved["physics"] == "heat"
    assert resolved["optimizer"] == "MMA"
    assert len(resolved["constraints"]) == 1
    assert resolved["constraints"][0]["type"] == "mean_temperature"
    assert summary["final_objective"] < summary["initial_objective"]
    assert math.isclose(summary["volume_fraction"], 0.4, abs_tol=2e-3)
    residuals = summary["response_constraint_residuals"]
    assert len(residuals) == 1
    assert residuals[0]["initial"] > 0.0
    assert residuals[0]["final"] <= 2e-3
    assert math.isfinite(residuals[0]["final"])
    kkt = summary["original_problem_kkt_estimate"]
    assert kkt["estimated"] is True
    assert kkt["method"] == "projected_nonnegative_least_squares"
    assert kkt["constraint_order"] == [
        "volume_fraction", "response_constraint"]
    assert isinstance(kkt["converged"], bool)
    assert len(kkt["inequality_multipliers"]) == 2
    for key in ("primal_infeasibility", "dual_infeasibility",
                "complementarity", "normalized_projected_stationarity",
                "bound_infeasibility", "multiplier_fit_residual"):
        assert math.isfinite(kkt[key]), key
    assert all(math.isfinite(value) and value >= 0.0
               for value in kkt["inequality_multipliers"])
    return summary


def main():
    if len(sys.argv) not in {2, 3}:
        raise SystemExit(
            "usage: check_heat_response_constraint.py PREFIX [OTHER_PREFIX]"
        )
    first = read_run(sys.argv[1])
    if len(sys.argv) == 3:
        second = read_run(sys.argv[2])
        assert abs(first["final_objective"] - second["final_objective"]) < 1e-12
        assert abs(first["response_constraint_residuals"][0]["final"] -
                   second["response_constraint_residuals"][0]["final"]) < 1e-12
        assert abs(first["volume_fraction"] - second["volume_fraction"]) < 1e-12
        first_kkt = first["original_problem_kkt_estimate"]
        second_kkt = second["original_problem_kkt_estimate"]
        for key in ("primal_infeasibility", "dual_infeasibility",
                    "complementarity", "normalized_projected_stationarity"):
            assert math.isclose(first_kkt[key], second_kkt[key],
                                rel_tol=1e-7, abs_tol=1e-9), key
        for left, right in zip(first_kkt["inequality_multipliers"],
                               second_kkt["inequality_multipliers"]):
            assert math.isclose(left, right, rel_tol=1e-7, abs_tol=1e-9)


if __name__ == "__main__":
    main()

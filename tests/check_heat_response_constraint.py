#!/usr/bin/env python3
"""Check constrained heat case feasibility and optional backend parity."""

import json
import math
import sys
from pathlib import Path


def read_run(prefix, require_initial_violation=True):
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
    if require_initial_violation:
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
                "complementarity", "normalized_complementarity",
                "normalized_projected_stationarity",
                "bound_infeasibility", "multiplier_fit_residual"):
        assert math.isfinite(kkt[key]), key
    assert all(math.isfinite(value) and value >= 0.0
               for value in kkt["inequality_multipliers"])
    return summary


def main():
    allow_initial_feasible = "--allow-initial-feasible" in sys.argv[1:]
    positional = [arg for arg in sys.argv[1:]
                  if arg != "--allow-initial-feasible"]
    if len(positional) not in {1, 2}:
        raise SystemExit(
            "usage: check_heat_response_constraint.py PREFIX [OTHER_PREFIX] "
            "[--allow-initial-feasible]"
        )
    first = read_run(positional[0], not allow_initial_feasible)
    if len(positional) == 2:
        second = read_run(positional[1], not allow_initial_feasible)
        assert abs(first["final_objective"] - second["final_objective"]) < 1e-12
        assert abs(first["response_constraint_residuals"][0]["final"] -
                   second["response_constraint_residuals"][0]["final"]) < 1e-12
        assert abs(first["volume_fraction"] - second["volume_fraction"]) < 1e-12
        first_kkt = first["original_problem_kkt_estimate"]
        second_kkt = second["original_problem_kkt_estimate"]
        for key in ("primal_infeasibility", "dual_infeasibility",
                    "normalized_complementarity",
                    "normalized_projected_stationarity"):
            assert math.isclose(first_kkt[key], second_kkt[key],
                                rel_tol=1e-7, abs_tol=1e-9), key
        for left, right in zip(first_kkt["inequality_multipliers"],
                               second_kkt["inequality_multipliers"]):
            assert math.isclose(left, right, rel_tol=1e-7, abs_tol=1e-9)


if __name__ == "__main__":
    main()

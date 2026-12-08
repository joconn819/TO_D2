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


if __name__ == "__main__":
    main()

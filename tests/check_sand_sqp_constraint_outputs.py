#!/usr/bin/env python3
"""Validate the bounded heat SAND response-constraint integration."""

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
    assert summary["physics"] == "heat"
    assert summary["formulation"] == "SAND"
    assert resolved["optimizer"] == "SAND_SQP"
    assert resolved["formulation"] == "SAND"
    assert resolved["name"].endswith("fixed-budget")
    assert resolved["optimization"]["iterations"] == 600
    assert summary["volume_fraction"] <= 0.4 + 1e-8
    residuals = summary["response_constraint_residuals"]
    assert len(residuals) == 1
    assert math.isfinite(residuals[0]["initial"])
    assert math.isfinite(residuals[0]["final"])
    assert residuals[0]["initial"] > 0.0
    assert residuals[0]["final"] <= 1e-5
    diagnostics = summary["sand_diagnostics"]
    assert summary["stop_reason"] == "iteration_limit"
    assert diagnostics["kkt_converged"] is False
    assert diagnostics["pde_residual_inf"] < 1e-8
    assert diagnostics["independent_state_gap_inf"] < 1e-7
    assert Path(str(prefix) + ".vtu").is_file()
    assert Path(str(prefix) + ".csv").is_file()


if __name__ == "__main__":
    main(sys.argv[1])

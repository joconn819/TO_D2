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
    assert Path(str(prefix) + ".vtu").is_file()
    assert Path(str(prefix) + ".csv").is_file()


if __name__ == "__main__":
    main(sys.argv[1])

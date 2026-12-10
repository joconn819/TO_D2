#!/usr/bin/env python3
"""Validate the bounded 2D full-space heat SAND smoke case."""

import json
import math
import sys
from pathlib import Path


def main(prefix):
    prefix = Path(prefix)
    summary_path = Path(str(prefix) + ".optimization.json")
    resolved_path = Path(str(prefix) + ".resolved.json")
    assert summary_path.is_file() and resolved_path.is_file()
    assert summary_path.stat().st_mtime_ns >= resolved_path.stat().st_mtime_ns
    summary = json.loads(summary_path.read_text())
    assert summary["physics"] == "heat"
    assert summary["formulation"] == "SAND"
    assert summary["final_objective"] <= summary["initial_objective"] + 1e-8
    assert summary["volume_fraction"] <= 0.4 + 1e-8
    diagnostics = summary["sand_diagnostics"]
    assert math.isfinite(diagnostics["pde_residual_inf"])
    assert diagnostics["pde_residual_inf"] < 1e-6
    assert math.isfinite(diagnostics["independent_state_gap_inf"])
    assert diagnostics["independent_state_gap_inf"] < 1e-4
    assert math.isfinite(diagnostics["projected_stationarity"])
    assert diagnostics["equality_restoration_calls"] > 0
    assert diagnostics["maximum_restoration_residual_after"] < 1e-8
    assert isinstance(diagnostics["kkt_converged"], bool)
    if not diagnostics["kkt_converged"]:
        assert summary["stop_reason"] != "feasible_and_stationary"
    assert Path(str(prefix) + ".vtu").is_file()
    assert Path(str(prefix) + ".csv").is_file()


if __name__ == "__main__":
    main(sys.argv[1])

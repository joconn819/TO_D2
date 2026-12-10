#!/usr/bin/env python3
"""Check the bounded 8x8 fixed-budget SAND cost probe."""

import json
import math
import sys
from pathlib import Path


def main(prefix):
    prefix = Path(prefix)
    summary = json.loads(Path(str(prefix) + ".optimization.json").read_text())
    assert summary["physics"] == "heat"
    assert summary["formulation"] == "SAND"
    assert summary["stop_reason"] == "iteration_limit"
    assert summary["iterations"] == 4  # Last zero-based SQP iteration index.
    assert summary["optimization_dofs"] == 145
    assert summary["final_objective"] < summary["initial_objective"]
    assert summary["volume_fraction"] <= 0.4 + 1e-10
    d = summary["sand_diagnostics"]
    assert d["variables"] == 145
    assert d["equalities"] == 81
    assert d["maximum_kkt_dimension"] == 227
    assert d["qp_solves"] > 0
    assert d["estimated_dense_numeric_bytes"] == 1234232
    assert d["kkt_converged"] is False
    assert d["projected_stationarity"] > 1e-6
    assert d["pde_residual_inf"] < 1e-10
    assert d["independent_state_gap_inf"] < 1e-10
    for key in (
        "equality_jacobian_seconds", "qp_solve_seconds",
        "feasibility_restoration_seconds",
    ):
        assert math.isfinite(d[key]) and d[key] > 0.0, key
    for suffix in (".csv", ".linear-solves.csv", ".resolved.json", ".vtu"):
        assert Path(str(prefix) + suffix).is_file(), suffix


if __name__ == "__main__":
    main(sys.argv[1])

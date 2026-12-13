#!/usr/bin/env python3
"""Check KKT output for constrained 3D heat with passive design cells."""

import json
import math
import sys
from pathlib import Path


def main():
    if len(sys.argv) != 2:
        raise SystemExit("usage: check_heat_response_constraint_fixed_region_3d.py PREFIX")
    prefix = Path(sys.argv[1])
    summary = json.loads(Path(str(prefix) + ".optimization.json").read_text())
    resolved = json.loads(Path(str(prefix) + ".resolved.json").read_text())
    assert resolved["dimension"] == 3
    assert len(resolved["domain_regions"]) == 1
    assert resolved["domain_regions"][0]["role"] == "nondesign_void"
    assert resolved["domain_regions"][0]["name"] == "cold-face-keepout"
    assert math.isclose(summary["volume_fraction"], 0.4, abs_tol=2e-3)
    assert summary["response_constraint_residuals"][0]["final"] <= 0.0
    kkt = summary["original_problem_kkt_estimate"]
    assert kkt["estimated"] is True
    assert len(kkt["inequality_multipliers"]) == 2
    design_count = (kkt["free_variables"] + kkt["active_lower_bounds"] +
                    kkt["active_upper_bounds"])
    assert design_count == 18
    for key in ("normalized_complementarity",
                "normalized_projected_stationarity",
                "multiplier_fit_residual"):
        assert math.isfinite(kkt[key]), key
    print("3D fixed-region heat response KKT fields are valid")


if __name__ == "__main__":
    main()

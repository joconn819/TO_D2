#!/usr/bin/env python3
"""Check signed KS bounds in the archived two-update bracket runs."""
import json
import math
import sys
from pathlib import Path

root = Path(sys.argv[1])
results = {}
for mode in ("normalized", "conservative"):
    for backend in ("serial", "cuda"):
        result = json.loads((root / f"{mode}-{backend}.log").read_text().splitlines()[-1])
        ks = result["final_ks_maximum_principal_stress"]
        peak = result["final_sampled_maximum_principal_stress"]
        gap = result["final_ks_minus_sampled_signed"]
        assert math.isclose(ks - peak, gap, abs_tol=1e-10)
        shift = math.log(result["sample_count"]) / 2
        assert (-shift - 1e-10 <= gap <= 1e-10 if mode == "normalized"
                else -1e-10 <= gap <= shift + 1e-10)
        assert result["iterations"] == 2 and result["relative_residual"] < 1e-8
        results[mode, backend] = (ks, peak)
    assert all(abs(a-b) < 1e-6 for a, b in zip(
        results[mode, "serial"], results[mode, "cuda"]))
print("Four bracket runs satisfy signed KS bounds and backend tolerances")

#!/usr/bin/env python3
"""Compare native and independently assembled two-sink solid responses."""
import argparse
import json
import math
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native", type=Path)
    parser.add_argument("independent", type=Path)
    args = parser.parse_args()
    native = json.loads(args.native.read_text())
    independent = json.loads(args.independent.read_text())["metrics"]
    errors = {}
    for key in ("thermal_compliance", "maximum_temperature", "generated_heat"):
        errors[key] = abs(native[key]-independent[key]) / max(abs(native[key]), 1e-30)
    if len(native["sink_heat_rates"]) != len(independent["sink_heat_rates"]):
        raise ValueError("sink count mismatch")
    for i, (a, b) in enumerate(zip(native["sink_heat_rates"], independent["sink_heat_rates"])):
        errors[f"sink_{i}"] = abs(a-b) / max(abs(a), 1e-30)
    if (not all(math.isfinite(x) and x <= 1e-8 for x in errors.values()) or
            independent["relative_free_residual"] > 1e-8 or
            independent["relative_balance_error"] > 1e-8):
        raise ValueError(f"solid reference mismatch {errors}")
    print(json.dumps({"relative_errors": errors, "status": "passed"}, indent=2))


if __name__ == "__main__":
    main()

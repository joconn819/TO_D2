#!/usr/bin/env python3
"""Validate and summarize CUDA production-operator profile files."""
import argparse
import json
from pathlib import Path


def check(path, physics, require_resident, expected_setup_calls=None, require_no_outside_d2h=False, require_stress_ks=False):
    data = json.loads(path.read_text())
    prefix = f"topd2.{physics}."
    for phase in ("setup", "coefficients", "solve", "energy"):
        row = data[prefix + phase]
        if row["calls"] < 1 or row["host_region_seconds"] < 0:
            raise ValueError(f"invalid {phase} region")
        if any(row[key] < 0 for key in ("h2d_bytes", "d2h_bytes", "h2d_calls", "d2h_calls")):
            raise ValueError(f"invalid {phase} copy count")
    if expected_setup_calls is not None:
        if expected_setup_calls < 1 or data[prefix + "setup"]["calls"] != expected_setup_calls:
            raise ValueError("unexpected operator setup count")
    if require_no_outside_d2h and data.get("outside", {}).get("d2h_bytes", 0) != 0:
        raise ValueError("unexpected device-to-host transfer outside operator regions")
    if require_stress_ks:
        if physics != "elasticity":
            raise ValueError("stress KS requires elasticity")
        ks = data[prefix + "stress_ks"]
        if ks["calls"] < 1 or ks["h2d_calls"] > 1:
            raise ValueError("stress KS mask must be reused")
        if data.get("outside", {}).get("d2h_bytes", 0) or data.get("outside", {}).get("h2d_bytes", 0):
            raise ValueError("unexpected transfers outside operator regions")
    solve = data[prefix + "solve"]
    if solve["h2d_bytes"] == 0:
        raise ValueError("expected CUDA right-hand-side transfers")
    if require_resident and solve["d2h_bytes"] != 0:
        raise ValueError("unexpected device-to-host transfer during solve")
    return data


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("profile", type=Path)
    p.add_argument("--physics", choices=("heat", "elasticity"), required=True)
    p.add_argument("--require-resident", action="store_true")
    p.add_argument("--setup-calls", type=int)
    p.add_argument("--no-outside-d2h", action="store_true")
    p.add_argument("--require-stress-ks", action="store_true")
    args = p.parse_args()
    print(json.dumps(check(args.profile, args.physics, args.require_resident, args.setup_calls, args.no_outside_d2h, args.require_stress_ks), indent=2))

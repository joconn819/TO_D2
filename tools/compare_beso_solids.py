#!/usr/bin/env python3
"""Compare audited BESO and control solids at equal retained-cell volume."""
import argparse
import json
from pathlib import Path

from render_beso_solid_qualification import member_widths


def measure(profile_path, audit_path):
    profile = json.loads(profile_path.read_text())
    audit = json.loads(audit_path.read_text())
    if not audit["passed"]:
        raise ValueError("solid audit did not pass")
    return {"solid_compliance": audit["solid_reanalysis"]["compliance"],
            "perimeter_edges_per_solid_cell": audit["topology"]["perimeter_edges_per_solid_cell"],
            "member_width_proxy": member_widths(profile["mask"], min(profile["spacing"])),
            "retained_cells": audit["retained_cells"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("beso_profile", "beso_audit", "control_profile", "control_audit"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    beso = measure(args.beso_profile, args.beso_audit)
    control = measure(args.control_profile, args.control_audit)
    if beso["retained_cells"] != control["retained_cells"]:
        parser.error("solid cell counts must match")
    print(json.dumps({"connected_beso": beso, "oc_simp3": control,
                      "beso_relative_compliance_above_oc":
                      beso["solid_compliance"] / control["solid_compliance"] - 1},
                     indent=2, sort_keys=True))


if __name__ == "__main__":
    main()

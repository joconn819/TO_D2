#!/usr/bin/env python3
"""Independently solve the full-domain MBB realized Q1 solid."""
import argparse
import json
from pathlib import Path

import numpy as np
from mbb_full_q1_reference import solve_full_mbb_q1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("resolved", "profile", "native"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--refinement-level", type=int, default=0)
    args = parser.parse_args()
    case, profile, native = [json.loads(p.read_text()) for p in
                             (args.resolved, args.profile, args.native)]
    mesh = case["mesh"]
    nx, ny = mesh["nx"], mesh["ny"]
    mask = np.asarray(profile["mask"])
    if (case["benchmark"] != "mbb_full" or profile["source_run_id"] != case["name"] or
            profile["mesh_dimensions"] != [nx, ny] or mask.shape != (ny,nx)):
        raise ValueError("profile and case mismatch")
    if not 0 <= args.refinement_level <= 2:
        raise ValueError("reference refinement level must be in [0, 2]")
    factor = 2**args.refinement_level
    if (native["polynomial_degree"] != 1 or
            native["effective_subdivisions"] != [nx*factor, ny*factor]):
        raise ValueError("native result must use the matching Q1 refinement")
    mask = mask.repeat(factor, axis=0).repeat(factor, axis=1)
    nx, ny = nx*factor, ny*factor
    result = solve_full_mbb_q1(np.ones((ny,nx)), solid_mask=mask,
        width=mesh["width"], height=mesh["height"],
        young=case["material"]["young_modulus"],
        poisson=case["material"]["poisson_ratio"], point_force=case["load"]["point_force"])
    error = abs(result["compliance"]-native["compliance"])/abs(native["compliance"])
    if (error > 1e-8 or result["relative_free_residual"] > 1e-9 or
            result["relative_vertical_force_imbalance"] > 1e-9 or
            abs(result["horizontal_support_reaction"]) > 1e-8):
        raise ValueError("independent solid check failed")
    print(json.dumps({"reference": result, "relative_compliance_error": error}, indent=2))


if __name__ == "__main__":
    main()

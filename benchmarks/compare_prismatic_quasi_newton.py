#!/usr/bin/env python3
"""Compare two independently audited, nested prismatic search fields."""
import argparse
import json
from pathlib import Path

import numpy as np

from elasticity_3d_q1_reference import read_vtu_density_3d


def compare(coarse_dir, fine_dir, coarse_case, fine_case, warm_start=False):
    a, b = (json.loads(p.read_text()) for p in (coarse_case, fine_case))
    for key in ("physics", "benchmark", "material", "load", "optimizer", "linear_solver",
                "operator_representation", "formulation"):
        if a[key] != b[key]:
            raise ValueError(f"unmatched {key}")
    oa, ob = a["optimization"].copy(), b["optimization"].copy()
    if warm_start:
        if not ob.pop("initial_design_file", None):
            raise ValueError("fine case requires a warm seed")
        oa.pop("initial_design_file", None)
    if oa != ob:
        raise ValueError("unmatched optimization settings")
    ca, cb = a["mesh"], b["mesh"]
    for axis in ("width", "height", "depth"):
        if ca[axis] != cb[axis]:
            raise ValueError("unmatched physical domain")
    if any(cb[k] != 2*ca[k] for k in ("nx", "ny", "nz")):
        raise ValueError("expected a twofold nested refinement")
    def load(directory, case):
        name = case["name"]
        audit_path = directory/(name+".audit.json")
        if not audit_path.exists():
            raise ValueError("independent audit required")
        audit = json.loads(audit_path.read_text())
        density = np.asarray(read_vtu_density_3d(directory/(name+".vtu")).density)
        return audit, density
    ac, xc = load(coarse_dir, a)
    af, xf = load(fine_dir, b)
    restricted = xf.reshape(xc.shape[0], 2, xc.shape[1], 2, xc.shape[2], 2).mean(axis=(1, 3, 5))
    return dict(coarse=ac, fine=af,
                relative_objective_change=af["objective"]/ac["objective"]-1.,
                mean_absolute_density_difference=float(np.mean(abs(restricted-xc))),
                threshold_agreement=float(np.mean((restricted >= .5) == (xc >= .5))),
                qualification="Two matched discrete rungs; further refinement is needed for mesh convergence.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--coarse-dir", type=Path, required=True)
    parser.add_argument("--fine-dir", type=Path, required=True)
    parser.add_argument("--coarse-case", type=Path, required=True)
    parser.add_argument("--fine-case", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--warm-start", action="store_true")
    args = parser.parse_args()
    args.output.write_text(json.dumps(compare(args.coarse_dir, args.fine_dir, args.coarse_case,
                                            args.fine_case, args.warm_start), indent=2, allow_nan=False)+"\n")

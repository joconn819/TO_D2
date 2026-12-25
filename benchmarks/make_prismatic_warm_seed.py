#!/usr/bin/env python3
"""Prolong a nested prismatic raw design and restore its filtered volume."""
import argparse
import csv
import json
from pathlib import Path
import sys

import numpy as np
from scipy.ndimage import convolve
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"tools"))
from case_config import load_case, structured_design_domain_identity


def make(case_path, coarse_path):
    case = load_case(case_path)
    mesh, opt = case["mesh"], case["optimization"]
    nx, ny, nz = (mesh[k] for k in ("nx", "ny", "nz"))
    if (nx, ny, nz) != (48, 24, 24):
        raise ValueError("seed transfer is limited to the 24-to-48 rung")
    with coarse_path.open() as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 24*12*12 or any(int(r["active_design_index"]) != i for i, r in enumerate(rows)):
        raise ValueError("invalid coarse raw design")
    x = np.array([float(r["design_value"]) for r in rows]).reshape(12, 12, 24)
    if np.any(~np.isfinite(x)) or np.any(x < .001) or np.any(x > 1.):
        raise ValueError("invalid coarse values")
    for axis in range(3):
        x = x.repeat(2, axis=axis)
    spacing = (mesh["depth"]/nz, mesh["height"]/ny, mesh["width"]/nx)
    radius = opt["filter_radius"]
    rz, ry, rx = (int(np.ceil(radius/h)) for h in spacing)
    k, j, i = np.ogrid[-rz:rz+1, -ry:ry+1, -rx:rx+1]
    kernel = np.maximum(0., radius-np.sqrt((k*spacing[0])**2+(j*spacing[1])**2+(i*spacing[2])**2))
    norm = convolve(np.ones_like(x), kernel, mode="constant")
    lower = opt["minimum_density"]
    def volume(shift):
        return float(np.mean(convolve(np.clip(x+shift, lower, 1.), kernel, mode="constant")/norm))
    shift = brentq(lambda s: volume(s)-opt["volume_fraction"], -1., 1., xtol=1e-14)
    x = np.clip(x+shift, lower, 1.)
    identity, count, order = structured_design_domain_identity(case, case_path)
    if count != x.size:
        raise ValueError("target identity mismatch")
    return dict(schema_version=1, dimension=3, effective_subdivisions=[nx, ny, nz],
                design_order=order, design_domain_identity=identity, values=x.ravel().tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=Path, required=True)
    parser.add_argument("--coarse-design", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(make(args.case, args.coarse_design), indent=2, allow_nan=False)+"\n")

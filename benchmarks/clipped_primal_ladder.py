#!/usr/bin/env python3
"""Nested conforming lower bounds for the archived clipped-load density."""
import argparse
import json
from pathlib import Path

import numpy as np

from clipped_traction_bound import ROOT, lower_bound, read_vtu_density_3d


def run():
    path = ROOT/"docs/assets/data/prismatic-cantilever-20261216/prismatic-cantilever-3d-12.vtu"
    coefficient = .001+.999*np.asarray(read_vtu_density_3d(path).density)**3
    results = []
    for factor in (1, 2):
        refined = coefficient
        for axis in range(3):
            refined = refined.repeat(factor, axis=axis)
        value, residual, resultant = lower_bound(refined, [2., 1., 1.], .4, .6, (.4, .6), -1.)
        if results and value < results[-1]["compliance_lower"]-1e-9:
            raise ValueError("nested conforming lower bound decreased")
        results.append(dict(refinement_factor=factor, cells_xyz=list(map(int, refined.shape[::-1])),
                            compliance_lower=value, residual=residual, resultant=resultant))
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(), indent=2, allow_nan=False)+"\n")

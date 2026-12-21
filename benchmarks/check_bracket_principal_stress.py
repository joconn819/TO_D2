#!/usr/bin/env python3
"""Check principal stress conventions and archived bracket refinement results."""
import argparse
import json
from pathlib import Path

import numpy as np

from l_bracket_stress_reference import principal_stresses, von_mises

ROOT = Path(__file__).resolve().parents[1]


def check(directory):
    # Uniaxial tension, compression, pure shear and hydrostatic pressure.
    tests = np.array([[8., 0., 0., 0., 0., 0.],
                      [-8., 0., 0., 0., 0., 0.],
                      [0., 0., 0., 3., 0., 0.],
                      [-5., -5., -5., 0., 0., 0.]])
    expected = [[0, 0, 8], [-8, 0, 0], [-3, 0, 3], [-5, -5, -5]]
    np.testing.assert_allclose(principal_stresses(tests), expected, atol=1e-14)
    np.testing.assert_allclose(principal_stresses([[0., 0., 3.]]),
                               [[-3., 0., 3.]], atol=1e-14)
    rng = np.random.default_rng(12)
    stress = rng.normal(size=(100, 6))
    principal = principal_stresses(stress)
    vm, _ = von_mises(stress)
    from_principal = np.sqrt(((principal[:, 0]-principal[:, 1])**2 +
                              (principal[:, 1]-principal[:, 2])**2 +
                              (principal[:, 2]-principal[:, 0])**2)/2)
    np.testing.assert_allclose(vm, from_principal, rtol=1e-13, atol=1e-13)
    result = {}
    for dim in (2, 3):
        levels = []
        for refinement in (1, 2, 3):
            row = json.loads((directory / f"{dim}d-r{refinement}.json").read_text())
            if isinstance(row, list):
                row = row[0]
            prior = json.loads((ROOT / "docs/assets/data/l-bracket-region-stress-20261221" /
                                f"{dim}d-r{refinement}.json").read_text())
            if isinstance(prior, list):
                prior = prior[0]
            np.testing.assert_allclose(row["region_rms_von_mises"],
                                       prior["region_rms_von_mises"], rtol=1e-10)
            lo, hi = row["region_minimum_principal_stress"], row["region_maximum_principal_stress"]
            assert np.isfinite([lo, hi]).all() and lo < hi
            assert row["minimum_principal_stress"] <= lo <= hi <= row["maximum_principal_stress"]
            assert row.get("free_residual", row.get("relative_free_residual")) < 1e-8
            levels.append([lo, hi])
        result[f"{dim}d"] = {"regional_extrema": levels,
                             "last_magnitude_changes": [
                                 abs(levels[-1][i]/levels[-2][i])-1 for i in (0, 1)]}
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", type=Path,
                        default=ROOT / "docs/assets/data/l-bracket-principal-stress-20261221")
    print(json.dumps(check(parser.parse_args().directory), indent=2))

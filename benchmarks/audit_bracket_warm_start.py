#!/usr/bin/env python3
"""Check the warm-started 3D bracket against independent Q1 analysis."""
import argparse
import json
import math

from audit_bracket_principal_40 import ROOT, audit, read_density, LBracket, np, Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="parent of serial and cuda output directories")
    args = parser.parse_args()
    case = ROOT / "cases/l-bracket-3d-maximum-principal-warm-40.json"
    source = ROOT / ("docs/assets/data/bracket-sampled-peak-20261224/conservative-serial/"
                     "l-bracket-3d-maximum-principal-portable-objective-conservative.density.csv")
    model = LBracket(20, 2)
    field = read_density(source, 20, 2)
    initial, _, _ = model.evaluate(np.array([field[tuple(p)] for p in model.origins]),
                                   2., "maximum_principal")
    initial_ks = initial["ks"] + math.log(initial["sample_count"])/2
    a, fa, ra = audit(args.directory / "serial", "maximum", case)
    b, fb, rb = audit(args.directory / "cuda", "maximum", case)
    for history in (a, b):
        if (len(history) != 41 or
            abs(float(history[0]["ks_maximum_principal_stress"])-initial_ks) > 1e-6 or
            abs(float(history[0]["compliance"])-initial["compliance"]) > 1e-4):
            raise ValueError("warm initial state differs from source design")
    gaps = {key: max(abs(float(x[key])-float(y[key]))/max(1., abs(float(x[key])))
                     for x, y in zip(a, b)) for key in a[0]}
    density_gap = max(abs(fa[k]-fb[k]) for k in fa)
    print(json.dumps(dict(initial_reference=initial, serial=ra, cuda=rb,
                          maximum_scaled_history_gaps=gaps, maximum_density_gap=density_gap,
                          trajectory_parity=max(*gaps.values(), density_gap) <= 1e-6), indent=2))


if __name__ == "__main__":
    main()

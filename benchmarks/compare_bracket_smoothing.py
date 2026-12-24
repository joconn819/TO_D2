#!/usr/bin/env python3
"""Audit two portable bracket runs for a specified KS smoothing case."""
import argparse
import json
from pathlib import Path

from audit_bracket_principal_40 import audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("case", type=Path)
    args = parser.parse_args()
    a, fa, ra = audit(args.directory/"maximum-serial", "maximum", args.case)
    b, fb, rb = audit(args.directory/"maximum-cuda", "maximum", args.case)
    if len(a) != len(b) or fa.keys() != fb.keys():
        raise ValueError("incompatible backend outputs")
    gaps = {key: max(abs(float(x[key])-float(y[key]))/max(1., abs(float(x[key])))
                     for x,y in zip(a,b)) for key in a[0]}
    density = max(abs(fa[k]-fb[k]) for k in fa)
    print(json.dumps({"serial": ra, "cuda": rb, "maximum_scaled_history_gaps": gaps,
                      "maximum_density_gap": density,
                      "trajectory_parity": max(*gaps.values(), density) <= 1e-6}, indent=2))


if __name__ == "__main__":
    main()

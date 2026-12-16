#!/usr/bin/env python3
"""Compare independently optimized bridge grids by conservative averaging."""
import argparse
import json
from pathlib import Path

import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coarse", type=Path)
    parser.add_argument("fine", type=Path)
    args = parser.parse_args()
    coarse, fine = (json.loads(p.read_text()) for p in (args.coarse, args.fine))
    for key in ("dimension", "lengths", "support_width", "deck_thickness", "filter_radius",
                "volume_target", "poisson_ratio", "minimum_modulus"):
        if coarse[key] != fine[key]:
            raise ValueError(f"physical parameter mismatch: {key}")
    counts = coarse["counts"]
    if fine["counts"] != [2*n for n in counts]:
        raise ValueError("expected a doubled grid")
    a = np.array(coarse["density"]).reshape(counts[::-1])
    b = np.array(fine["density"]).reshape(fine["counts"][::-1])
    shape = tuple(v for n in counts[::-1] for v in (n, 2))
    b = b.reshape(shape).mean(axis=tuple(range(1, len(shape), 2)))
    ca, cb = (v["history"][-1]["compliance"] for v in (coarse, fine))
    print(json.dumps(dict(coarse_compliance=ca, fine_compliance=cb,
                          relative_change=(cb-ca)/ca,
                          mean_absolute_density_difference=float(np.mean(abs(a-b))),
                          threshold_agreement=float(np.mean((a >= .5) == (b >= .5))),
                          stop_reasons=[v["stop_reason"] for v in (coarse, fine)]), indent=2))


if __name__ == "__main__":
    main()

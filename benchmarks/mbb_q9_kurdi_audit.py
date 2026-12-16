#!/usr/bin/env python3
"""Audit TO_D2 Q9 fields against an independent plane stress assembly."""
import argparse
import csv
import json
from pathlib import Path
import sys

import numpy as np

from mbb_q2_reference import solve_half_mbb_q2

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "realization"))
from density_input import read_vtu_density


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path, required=True)
    args = parser.parse_args()
    results = []
    for tag, penalty in (("p20", 2.), ("p23", 2.3)):
        name = "mbb-q9-kurdi-" + tag
        grid = read_vtu_density(args.directory/tag/(name+".vtu"))
        with (args.directory/tag/(name+".csv")).open() as stream:
            history = list(csv.DictReader(stream))
        native = float(history[-1]["compliance"])
        ref = solve_half_mbb_q2(np.asarray(grid.density), penalty=penalty,
                                minimum_stiffness_ratio=1e-5)
        gap = abs(ref["compliance"]/native-1)
        if gap > 1e-8 or ref["relative_free_residual"] > 1e-8:
            raise ValueError("independent response gate failed")
        results.append(dict(penalty=penalty, native_compliance=native,
                            independent=ref, relative_response_gap=gap,
                            relative_to_published_q9= native/197.2-1))
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()

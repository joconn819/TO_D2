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
    selection = parser.add_mutually_exclusive_group(required=True)
    selection.add_argument("--directory", type=Path)
    selection.add_argument("--fine-prefix", type=Path,
                           help="99x33 p=2 case output prefix")
    args = parser.parse_args()
    if args.fine_prefix:
        prefix = str(args.fine_prefix)
        grid = read_vtu_density(Path(prefix + ".vtu"))
        if (grid.nx, grid.ny) != (99, 33):
            raise ValueError("expected a 99x33 field")
        native = json.loads(Path(prefix + ".optimization.json").read_text())["final_objective"]
        result = solve_half_mbb_q2(np.asarray(grid.density), penalty=2.,
                                   minimum_stiffness_ratio=1e-5)
        error = abs(result["compliance"]/native-1)
        if error > 1e-8 or result["relative_free_residual"] > 1e-8:
            raise ValueError("independent response gate failed")
        result.update(native_compliance=native, relative_native_error=error,
                      relative_to_published_q9=native/194.8-1)
        print(json.dumps(result, indent=2))
        return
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

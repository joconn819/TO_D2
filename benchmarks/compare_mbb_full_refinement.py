#!/usr/bin/env python3
"""Compare matched full-MBB runs and restrict fine density to a coarse grid."""
import argparse
import csv
import json
from pathlib import Path
from mbb_full_q1_reference import _read_density


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("coarse", "serial", "cuda"):
        parser.add_argument(name, type=Path, help="output prefix without extension")
    args = parser.parse_args()

    def path(prefix, suffix):
        return Path(str(prefix)+suffix)

    def history(prefix):
        with path(prefix, ".csv").open() as stream:
            return list(csv.DictReader(stream))

    def density(prefix, nx, ny):
        return _read_density(path(prefix, ".vtu"), nx, ny, 3., 1.)

    a, b = history(args.serial), history(args.cuda)
    if not a or len(a) != len(b):
        raise ValueError("different history lengths")
    errors = {key: max(abs(float(x[key])-float(y[key])) for x, y in zip(a,b))
              for key in ("compliance", "volume_fraction", "max_design_change", "gray_fraction")}
    coarse = density(args.coarse, 120, 40)
    fine = density(args.serial, 240, 80)
    other = density(args.cuda, 240, 80)
    density_error = float(abs(fine-other).max())
    restricted = fine.reshape(40, 2, 120, 2).mean(axis=(1,3))
    difference = abs(restricted-coarse)
    if max(errors.values()) > 1e-6 or density_error > 1e-6:
        raise ValueError(f"backend mismatch {errors}, {density_error}")
    print(json.dumps({"history_rows": len(a), "backend_maximum_history_errors": errors,
                      "backend_maximum_density_error": density_error,
                      "fine_final_change": float(a[-1]["max_design_change"]),
                      "restricted_density_mean_absolute_difference": float(difference.mean()),
                      "restricted_density_maximum_absolute_difference": float(difference.max())},
                     indent=2))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Check matched two-sink histories, fields and connected-solid evidence."""
import argparse
import csv
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from density_input import read_vtu_density


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("serial_prefix", type=Path)
    parser.add_argument("cuda_prefix", type=Path)
    parser.add_argument("solid_prefix", type=Path)
    args = parser.parse_args()

    def file(prefix, suffix):
        return Path(str(prefix) + suffix)

    def history(prefix):
        with file(prefix, ".csv").open() as stream:
            return list(csv.DictReader(stream))

    a, b = history(args.serial_prefix), history(args.cuda_prefix)
    if not a or len(a) != len(b):
        raise ValueError("unequal or empty histories")
    errors = {}
    for field in ("objective", "volume_fraction", "max_design_change", "gray_fraction"):
        errors[field] = max(abs(float(x[field])-float(y[field])) for x, y in zip(a, b))
    if max(errors.values()) > 1e-7:
        raise ValueError(f"backend history mismatch {errors}")
    grids = [read_vtu_density(file(p, ".vtu")) for p in
             (args.serial_prefix, args.cuda_prefix)]
    if (grids[0].nx, grids[0].ny) != (grids[1].nx, grids[1].ny):
        raise ValueError("different grid dimensions")
    density_error = max(abs(x-y) for ra, rb in zip(grids[0].density, grids[1].density)
                        for x, y in zip(ra, rb))
    if density_error > 1e-7:
        raise ValueError(f"backend density mismatch {density_error}")
    solid = json.loads(file(args.solid_prefix, ".reanalysis.json").read_text())
    repair = json.loads(file(args.solid_prefix, ".repair.json").read_text())
    if (solid["relative_free_residual"] > 1e-8 or
            solid["relative_heat_imbalance"] > 1e-8 or
            abs(sum(solid["sink_heat_rates"])-solid["sink_heat_rate"]) > 1e-8 or
            min(solid["sink_heat_rates"]) <= 0 or
            solid["retained_cells"] != repair["target_cells"]):
        raise ValueError("solid validation failed")
    print(json.dumps({"history_rows": len(a), "maximum_history_absolute_errors": errors,
                      "maximum_density_absolute_error": density_error,
                      "solid_validation": "passed"}, indent=2))


if __name__ == "__main__":
    main()

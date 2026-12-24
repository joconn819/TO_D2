#!/usr/bin/env python3
"""Extract an indexed raw design from a 3D bracket density export."""
import argparse
import csv
from pathlib import Path

from audit_bracket_3d_projected_kkt import read_raw
from l_bracket_stress_reference import LBracket


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("density", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    values = read_raw(args.density, LBracket(20, 2))
    if any(not .001 <= value <= 1 for value in values):
        raise ValueError("raw density outside bounds")
    with args.output.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("active_design_index", "design_value"))
        writer.writerows((i, format(value, ".17g")) for i, value in enumerate(values))


if __name__ == "__main__":
    main()

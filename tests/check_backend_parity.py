#!/usr/bin/env python3
"""Compare numerical histories from two execution backends."""

import csv
import math
import sys
from pathlib import Path


def read_history(path):
    with Path(path).open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise SystemExit(f"empty history: {path}")
    return rows


def main(serial_path, cuda_path):
    serial = read_history(serial_path)
    cuda = read_history(cuda_path)
    if len(serial) != len(cuda):
        raise SystemExit("CPU and CUDA histories have different iteration counts")
    columns = set(serial[0])
    if columns != set(cuda[0]):
        raise SystemExit("CPU and CUDA histories have different columns")
    if "objective" in columns:
        metric = "objective"
    elif "compliance" in columns:
        metric = "compliance"
    else:
        raise SystemExit("history must contain an objective or compliance column")
    numeric_columns = (metric, "volume_fraction", "max_design_change")
    if "material_interpolation" in columns:
        for row_index, (serial_row, cuda_row) in enumerate(zip(serial, cuda)):
            if serial_row["material_interpolation"] != cuda_row["material_interpolation"]:
                raise SystemExit(
                    "material_interpolation differs at history row "
                    f"{row_index}"
                )
        numeric_columns += ("material_parameter", "gray_fraction")
    if "projection_beta" in columns:
        numeric_columns += ("projection_beta",)
    for response in ("displacement_projection", "displacement_magnitude"):
        if response in columns:
            numeric_columns += (response, "displacement_constraint_residual")
    for index, (serial_row, cuda_row) in enumerate(zip(serial, cuda)):
        if serial_row["iteration"] != cuda_row["iteration"]:
            raise SystemExit(f"iteration mismatch at history row {index}")
        for column in numeric_columns:
            a = float(serial_row[column])
            b = float(cuda_row[column])
            if not math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-11):
                raise SystemExit(
                    f"{column} differs at iteration {serial_row['iteration']}: "
                    f"CPU={a}, CUDA={b}"
                )


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("usage: check_backend_parity.py CPU.csv CUDA.csv")
    main(sys.argv[1], sys.argv[2])

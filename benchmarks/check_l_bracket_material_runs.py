#!/usr/bin/env python3
"""Check the four archived three-update regional bracket runs."""
import argparse
import csv
import json
import math
from pathlib import Path


def rows(path, suffix):
    files = list(path.glob("*." + suffix + ".csv"))
    if len(files) != 1:
        raise ValueError(f"expected one {suffix} file in {path}")
    with files[0].open(newline="") as stream:
        return list(csv.DictReader(stream))


def check(root):
    names = ("serial-assembled", "serial-portable", "cuda-assembled", "cuda-portable")
    histories = [rows(root / name, "history") for name in names]
    densities = [rows(root / name, "density") for name in names]
    baseline = histories[0]
    if len(baseline) != 4 or len(densities[0]) != 256:
        raise ValueError("unexpected run size")
    gaps = {}
    for name, history, density in zip(names, histories, densities):
        if len(history) != 4 or len(density) != 256:
            raise ValueError("incomplete run")
        errors = []
        for a, b in zip(history, baseline):
            if a["iteration"] != b["iteration"]:
                raise ValueError("iteration mismatch")
            for key in ("compliance", "ks_von_mises_stress", "volume_fraction"):
                errors.append(abs(float(a[key])-float(b[key])) / max(abs(float(b[key])), 1e-12))
            if float(a["relative_solve_residual"]) > 1e-8:
                raise ValueError("state residual exceeded")
        for a, b in zip(density, densities[0]):
            if a["active_cell_index"] != b["active_cell_index"]:
                raise ValueError("cell order mismatch")
            errors.append(abs(float(a["density"])-float(b["density"])))
        if not all(map(math.isfinite, errors)) or max(errors) > 1e-7:
            raise ValueError("run parity exceeded")
        gaps[name] = max(errors)
    return gaps


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    print(json.dumps(check(parser.parse_args().directory), indent=2))

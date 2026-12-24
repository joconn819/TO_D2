#!/usr/bin/env python3
"""Cross-check heat and elasticity indicator rankings on deterministic frozen design fields."""

import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    results = {}
    rng = np.random.default_rng(20261224)
    with tempfile.TemporaryDirectory() as directory:
        directory = Path(directory)
        for physics in ("heat", "elasticity"):
            for dimension in (2, 3):
                suffix = "-3d" if dimension == 3 else ""
                case = json.loads((ROOT / f"cases/local-{physics}-adaptive{suffix}.json").read_text())
                case["mesh"].pop("roles", None)
                case["mesh"].update(nx=8, ny=8)
                if dimension == 3:
                    case["mesh"].update(nx=6, ny=6, nz=6)
                shape = (8, 8) if dimension == 2 else (6, 6, 6)
                case["mesh"]["roles"] = [0] * int(np.prod(shape))
                coordinates = np.indices(shape, dtype=float)
                coordinates /= np.array(shape).reshape((-1,) + (1,) * dimension) - 1
                x = coordinates[-1]
                y = coordinates[-2]
                fields = {
                    "gradient": 0.2 + 0.6*x,
                    "inclusion": np.where((x-.7)**2 + (y-.5)**2 < .12, .12, .75),
                    "stripes": np.where(np.sin(10*x + 5*y) > 0, .18, .82),
                    "random": rng.uniform(.15, .85, shape),
                }
                for name, values in fields.items():
                    case_path, design_path = directory / "case.json", directory / "design.csv"
                    case_path.write_text(json.dumps(case))
                    with design_path.open("w", newline="") as stream:
                        writer = csv.writer(stream)
                        writer.writerow(("active_design_index", "design_value"))
                        writer.writerows(enumerate(values.ravel()))
                    checker = (f"local_{physics}_indicator_check.py" if dimension == 2 else
                               "local_indicator_3d_check.py")
                    output = subprocess.check_output([
                        sys.executable, str(ROOT / "benchmarks" / checker),
                        "--case", str(case_path), "--design", str(design_path),
                        "--executable", str(args.executable.resolve())], text=True)
                    data = json.loads(output)
                    weighted = ((data["weighted_variants"]["arithmetic"] if dimension == 2
                                 else data["weighted_variant"]) if physics == "heat" else None)
                    results[f"{physics}_{dimension}d_{name}"] = {
                        "coarse_compliance": data["coarse_compliance"],
                        "nested_energy_difference": data["energy_error_squared"],
                        "unweighted_correlation": data["rank_correlation"],
                        "unweighted_selected_energy_fraction": data["selected_energy_fraction"],
                        "weighted_correlation": weighted["rank_correlation"] if weighted else None,
                        "weighted_selected_energy_fraction": weighted["selected_energy_fraction"] if weighted else None,
                        "selected_parent_fraction": data["selected_parent_fraction"],
                    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
    print(f"Validated {len(results)} frozen fields")


if __name__ == "__main__":
    main()

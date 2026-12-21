#!/usr/bin/env python3
"""Integrate active-cell densities on the imported 2D L-bracket."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True)
    parser.add_argument("--backend", choices=("serial", "cuda"), default="serial")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    name = "volume-bound-l-bracket-2d"
    case_path = ROOT / "cases" / (name + ".json")
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run([sys.executable, str(ROOT / "tools/topd2.py"), "run", str(case_path),
                        "--backend", args.backend, "--executable", args.executable,
                        "--output-dir", tmp], check=True, stdout=subprocess.DEVNULL)
        prefix = Path(tmp) / name
        result = json.loads(Path(str(prefix) + ".optimization.json").read_text())
        volumes = json.loads(Path(str(prefix) + ".volumes.json").read_text())
        with Path(str(prefix) + ".density.csv").open() as stream:
            density = [float(row["density"]) for row in csv.DictReader(stream)]
        with Path(str(prefix) + ".cell-centers.csv").open() as stream:
            centers = [(float(row["x_center"]), float(row["y_center"]))
                       for row in csv.DictReader(stream)]
        # The checked-in 20×20 mesh has square cells of side 0.05.
        area = 0.05 ** 2
        if len(density) != 256 or len(set(centers)) != len(density):
            raise ValueError("invalid active-cell field")
        material = math.fsum(density) * area
        domain = len(density) * area
        error = max(abs(volumes["design_domain"] - domain),
                    abs(volumes["design_material"] - material),
                    abs(volumes["volume_fraction"] - material / domain))
        if error > 1e-10 or abs(result["active_domain_measure"] - domain) > 1e-10:
            raise ValueError(f"active volume mismatch {error}")
        if any(bound["residual"] > 0.001 for bound in volumes["constraints"]):
            raise ValueError("volume bound violated")
        report = {"active_cells": len(density), "integrated_domain": domain,
                  "integrated_material": material, "maximum_error": error,
                  "volumes": volumes}
    (args.output / "verification.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()

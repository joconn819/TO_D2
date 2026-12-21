#!/usr/bin/env python3
"""Check physical volume and stress on the extruded L-bracket."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import sys

import numpy as np

from l_bracket_stress_reference import LBracket


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True)
    parser.add_argument("--backend", choices=("serial", "cuda"), default="serial")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    args.output.mkdir(parents=True, exist_ok=True)
    name = "volume-bound-l-bracket-3d"
    subprocess.run([sys.executable, str(root / "tools/topd2.py"), "run",
                    str(root / "cases" / (name + ".json")), "--backend", args.backend,
                    "--executable", args.executable, "--output-dir", str(args.output)],
                   check=True, stdout=subprocess.DEVNULL)
    prefix = args.output / name
    result = json.loads(Path(str(prefix) + ".optimization.json").read_text())
    volumes = json.loads(Path(str(prefix) + ".volumes.json").read_text())
    with Path(str(prefix) + ".density.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    density = np.array([float(row["density"]) for row in rows])
    centers = {(round(float(row["x"]) * 20 - .5),
                round(float(row["y"]) * 20 - .5),
                round(float(row["z"]) * 10 - .5)) for row in rows}
    expected = {(x, y, z) for x in range(20) for y in range(20) for z in range(2)
                if x < 8 or y < 8}
    if centers != expected or len(density) != len(expected):
        raise ValueError("incorrect active cells")
    material = math.fsum(density) * (.05 * .05 * .1)
    error = max(abs(volumes["design_domain"] - .128),
                abs(volumes["design_material"] - material),
                abs(result["volume_fraction"] - material / .128))
    metrics, _, _ = LBracket(20, 2).evaluate(density)
    stress_error = abs(metrics["ks"] - result["final_ks_von_mises_stress"])
    compliance_error = abs(metrics["compliance"] - result["final_compliance"])
    if (error > 1e-10 or stress_error > 1e-5 or compliance_error > 1e-4 or
            any(bound["residual"] > 1e-8 for bound in volumes["constraints"])):
        raise ValueError("volume or independent response mismatch")
    report = dict(active_cells=len(density), integrated_material=material,
                  volume_error=error, stress_error=stress_error,
                  compliance_error=compliance_error, constraints=volumes["constraints"])
    (args.output / "verification.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()

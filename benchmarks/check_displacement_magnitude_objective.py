#!/usr/bin/env python3
"""Verify a point-displacement magnitude objective by independent Q1 reanalysis."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

from displacement_constraint_reference import _read_density_vtu, solve_q1_cantilever

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True)
    parser.add_argument("--backend", choices=("serial", "cuda"), default="serial")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    name = "elasticity-displacement-magnitude-objective-2d"
    case = json.loads((ROOT / "cases" / (name + ".json")).read_text())
    case["backend"] = args.backend
    magnitude = case["response"]["magnitude"]
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "case.json"
        path.write_text(json.dumps(case))
        result = json.loads(subprocess.check_output([
            sys.executable, str(ROOT / "tools/topd2.py"), "run", str(path),
            "--executable", args.executable, "--output-dir", tmp
        ], text=True))
        prefix = Path(tmp) / name
        summary = json.loads(Path(str(prefix) + ".optimization.json").read_text())
        native = summary["objective_response"]
        if native["type"] != "displacement_magnitude":
            raise ValueError("unexpected objective type")
        case["constraints"] = [dict(magnitude, direction=[1, 0])]
        nx, ny = case["mesh"]["nx"], case["mesh"]["ny"]
        fields = (("initial", np.full((ny, nx), case["optimization"]["volume_fraction"])),
                  ("final", _read_density_vtu(Path(str(prefix) + ".vtu"), nx, ny)))
        report = {}
        for phase, density in fields:
            ref = solve_q1_cantilever(case, density, load_mode="exact_patch")
            raw = float(np.linalg.norm(ref["point_displacement"]))
            error = max(abs(raw - native[phase]) / max(raw, 1e-12),
                        abs(raw / magnitude["scale"] - summary[f"{phase}_objective"]) /
                        max(raw / magnitude["scale"], 1e-12))
            if error > 2e-6 or ref["relative_free_residual"] > 1e-8:
                raise ValueError(f"{phase} objective mismatch {error}")
            report[phase] = {"point_displacement": ref["point_displacement"],
                             "magnitude": raw, "relative_error": error}
        if report["final"]["magnitude"] >= report["initial"]["magnitude"]:
            raise ValueError("objective did not decrease")
        report["iterations"] = result["iterations"]
    (args.output / "verification.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()

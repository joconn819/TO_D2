#!/usr/bin/env python3
"""Verify 3D point displacement objectives with independent Q1 reanalysis."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

from elasticity_3d_q1_reference import solve
from density_grid_3d import read_vtu_density_3d

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True)
    parser.add_argument("--backend", choices=("serial", "cuda"), default="serial")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    report = {}
    for kind in ("projection", "magnitude"):
        name = f"displacement-{kind}-objective-3d"
        case = json.loads((ROOT / "cases" / (name + ".json")).read_text())
        case["backend"] = args.backend
        spec = case["response"][kind]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "case.json"
            path.write_text(json.dumps(case))
            subprocess.run([sys.executable, str(ROOT / "tools/topd2.py"), "run", str(path),
                            "--executable", args.executable, "--output-dir", tmp],
                           check=True, stdout=subprocess.DEVNULL)
            prefix = Path(tmp) / name
            summary = json.loads(Path(str(prefix) + ".optimization.json").read_text())
            density = np.asarray(read_vtu_density_3d(Path(str(prefix) + ".vtu")).density)
            native = summary["objective_response"]
            if native["type"] != "displacement_" + kind:
                raise ValueError("incorrect response type")
            results = {}
            for phase, field in (("initial", np.full_like(density, case["optimization"]["volume_fraction"])),
                                 ("final", density)):
                ref = solve(case, field, point=spec["point"])
                u = np.asarray(ref["point_displacement"])
                raw = float(np.linalg.norm(u) if kind == "magnitude" else
                            u @ (np.asarray(spec["direction"]) / np.linalg.norm(spec["direction"])))
                error = max(abs(raw - native[phase]) / max(abs(raw), 1e-12),
                            abs(raw / spec["scale"] - summary[f"{phase}_objective"]) /
                            max(abs(raw / spec["scale"]), 1e-12))
                if error > 2e-6 or ref["relative_free_residual"] > 1e-8:
                    raise ValueError(f"{name} {phase}: response mismatch {error}")
                results[phase] = {"point_displacement": u.tolist(), "response": raw,
                                  "relative_error": error}
            if summary["final_objective"] >= summary["initial_objective"]:
                raise ValueError("objective did not decrease")
            report[kind] = results
    (args.output / "verification.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()

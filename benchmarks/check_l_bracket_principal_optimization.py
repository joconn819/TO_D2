#!/usr/bin/env python3
"""Check the bounded 3D principal-stress pilots against independent Q1."""
import argparse
import csv
import json
from pathlib import Path
import sys
import tempfile
import subprocess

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
    model = LBracket(20, 2)
    report = {}
    for kind in ("maximum", "minimum"):
        name = f"l-bracket-3d-{kind}-principal-pilot"
        case = json.loads((root / "cases" / (name + ".json")).read_text())
        if args.backend == "cuda":
            case.update(backend="cuda", operator_representation="matrix_free",
                        linear_solver="CGJacobi")
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "case.json"
            path.write_text(json.dumps(case))
            result = json.loads(subprocess.check_output([
                sys.executable, str(root / "tools/topd2.py"), "run", str(path),
                "--executable", args.executable, "--output-dir", str(args.output.resolve())
            ], text=True))
        prefix = args.output / name
        with Path(str(prefix) + ".density.csv").open() as stream:
            density = np.array([float(row["density"]) for row in csv.DictReader(stream)])
        metrics, _, _ = model.evaluate(density, measure=kind + "_principal")
        key = f"final_ks_{kind}_principal_stress"
        stress_error = abs(metrics["ks"] - result[key])
        compliance_error = abs(metrics["compliance"] - result["final_compliance"])
        bound = case["constraints"][0].get("lower_bound", case["constraints"][0].get("upper_bound"))
        if (stress_error > 1e-5 or compliance_error > 1e-4 or
                (1 if kind == "maximum" else -1) * (metrics["ks"] - bound) > 1e-5 or
                result["iterations"] != 2 or result["volume_fraction"] > .400000001):
            raise SystemExit(f"{kind} principal verification failed: {result}, {metrics}")
        report[kind] = dict(initial_compliance=result["initial_compliance"],
                            final_compliance=result["final_compliance"],
                            normalized_ks=metrics["ks"],
                            sampled_extreme=metrics["sampled_minimum" if kind == "minimum"
                                                    else "sampled_maximum"],
                            stress_bound=bound,
                            volume_fraction=result["volume_fraction"],
                            independent_stress_error=stress_error,
                            independent_compliance_error=compliance_error)
        # Keep the portable case, history, density and verification in the archive.
        for suffix in (".resolved.json", ".optimization.json", ".progress.csv"):
            Path(str(prefix) + suffix).unlink()
    (args.output / "verification.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Check bounded 3D stress-objective pilots against independent Q1."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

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
    for name, measure, key, sign in (
        ("von-mises", "von_mises", "von_mises", 1),
        ("maximum-principal", "maximum_principal", "maximum_principal", 1),
        ("minimum-principal", "minimum_principal", "minimum_principal", -1),
    ):
        stem = f"l-bracket-3d-{name}-objective"
        case = json.loads((root / "cases" / (stem + ".json")).read_text())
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
        prefix = args.output / stem
        with Path(str(prefix) + ".density.csv").open() as stream:
            density = np.array([float(row["density"]) for row in csv.DictReader(stream)])
        metrics, _, _ = model.evaluate(density, measure=measure)
        initial = result[f"initial_ks_{key}_stress"]
        final = result[f"final_ks_{key}_stress"]
        stress_error = abs(metrics["ks"]-final)
        compliance_error = abs(metrics["compliance"]-result["final_compliance"])
        if (stress_error > 1e-5 or compliance_error > 1e-4 or sign*(final-initial) >= 0 or
                result["iterations"] != 2 or result["volume_fraction"] > .400000001):
            raise SystemExit(f"{measure} objective check failed: {result}, {metrics}")
        report[measure] = dict(initial_ks=initial, final_ks=final,
                                final_compliance=result["final_compliance"],
                                volume_fraction=result["volume_fraction"],
                                independent_stress_error=stress_error,
                                independent_compliance_error=compliance_error)
        for suffix in (".resolved.json", ".optimization.json", ".progress.csv"):
            path = Path(str(prefix) + suffix)
            if path.exists():
                path.unlink()
    (args.output / "verification.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()

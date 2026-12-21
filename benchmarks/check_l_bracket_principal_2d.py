#!/usr/bin/env python3
"""Verify 2D principal-stress pilots by independent Q1 reanalysis."""
import argparse
import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np

from l_bracket_stress_reference import LBracket


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True)
    parser.add_argument("--backend", choices=("serial", "cuda"), default="serial")
    parser.add_argument("--objectives", action="store_true",
                        help="check the three stress-objective cases")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    args.output.mkdir(parents=True, exist_ok=True)
    model = LBracket(20)
    report = {}
    kinds = ("von-mises", "maximum-principal", "minimum-principal") if args.objectives else (
        "maximum", "minimum")
    for kind in kinds:
        name = (f"l-bracket-2d-{kind}-objective" if args.objectives else
                f"l-bracket-2d-{kind}-principal-pilot")
        case = json.loads((root / "cases" / (name + ".json")).read_text())
        mesh = root / "cases" / case["mesh"]["file"]
        if args.backend == "cuda":
            case.update(backend="cuda", operator_representation="matrix_free",
                        linear_solver="CGJacobi")
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "case.json"
            shutil.copyfile(mesh, Path(tmp) / "mesh.msh")
            case["mesh"]["file"] = "mesh.msh"
            path.write_text(json.dumps(case))
            result = json.loads(subprocess.check_output([
                sys.executable, str(root / "tools/topd2.py"), "run", str(path),
                "--executable", args.executable, "--output-dir", str(args.output.resolve())
            ], text=True))
        prefix = args.output / name
        with Path(str(prefix) + ".density.csv").open() as stream:
            values = [float(row["density"]) for row in csv.DictReader(stream)]
        with Path(str(prefix) + ".cell-centers.csv").open() as stream:
            centers = list(csv.DictReader(stream))
        by_origin = {(round(float(c["x_center"])*20-.5),
                      round(float(c["y_center"])*20-.5)): values[i]
                     for i, c in enumerate(centers)}
        density = np.array([by_origin[tuple(origin)] for origin in model.origins])
        measure = kind.replace("-", "_") + ("" if args.objectives else "_principal")
        metrics, _, _ = model.evaluate(density, measure=measure)
        stress_error = abs(metrics["ks"] - result[f"final_ks_{measure}_stress"])
        compliance_error = abs(metrics["compliance"] - result["final_compliance"])
        sign = -1 if measure == "minimum_principal" else 1
        if args.objectives:
            bound = None
            response_failed = sign*(result[f"final_ks_{measure}_stress"] -
                                    result[f"initial_ks_{measure}_stress"]) >= 0
        else:
            bound = case["constraints"][0].get("lower_bound", case["constraints"][0].get("upper_bound"))
            response_failed = sign*(metrics["ks"]-bound) > 1e-5
        if (stress_error > 1e-5 or compliance_error > 1e-4 or
                response_failed or
                result["iterations"] != 2 or result["final_active_volume_fraction"] > .400000001):
            raise SystemExit(f"{kind} principal verification failed: {result}, {metrics}")
        report[kind] = dict(initial_compliance=result["initial_compliance"],
                            final_compliance=result["final_compliance"], normalized_ks=metrics["ks"],
                            sampled_extreme=metrics["sampled_minimum" if sign < 0
                                                    else "sampled_maximum"],
                            stress_bound=bound, independent_stress_error=stress_error,
                            independent_compliance_error=compliance_error)
        for suffix in (".resolved.json", ".optimization.json"):
            path = Path(str(prefix) + suffix)
            if path.exists():
                path.unlink()
    (args.output / "verification.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()

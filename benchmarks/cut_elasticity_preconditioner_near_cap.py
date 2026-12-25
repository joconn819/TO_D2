#!/usr/bin/env python3
"""Compare fixed-density cut preconditioners on the largest qualified mesh."""
import argparse
import json
from pathlib import Path
import shutil
import statistics
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT/"docs/assets/data/implicit-elasticity-cut-preconditioning/resolution-173x153"


def run(executable):
    results = {}
    with tempfile.TemporaryDirectory() as temporary:
        root = Path(temporary)
        for placement in range(3):
            shutil.copy(SOURCE/f"levelsets/p{placement}.csv", root/f"p{placement}.csv")
            for method, degree in (("ssor", None), ("chebyshev6", 6), ("chebyshev8", 8)):
                case = json.loads((SOURCE/f"cases/p{placement}-tuned.json").read_text())
                case["name"] = f"p{placement}-{method}"
                case["mesh"]["samples_file"] = f"p{placement}.csv"
                if degree:
                    case["linear_solver"] = "CGChebyshev"
                    case["implicit_elasticity_reference"]["chebyshev_degree"] = degree
                path = root/"case.json"
                path.write_text(json.dumps(case))
                rows = []
                for repeat in range(5):
                    start = time.monotonic()
                    result = subprocess.run([sys.executable, str(ROOT/"tools/topd2.py"), "run",
                        str(path), "--executable", str(executable), "--backend", "serial",
                        "--output-dir", str(root/"out")], check=True, capture_output=True,
                        text=True, timeout=180)
                    seconds = time.monotonic()-start
                    record = json.loads(result.stdout)
                    if (record["degrees_of_freedom"] > 12000 or
                            record["empty_intersected_cells"] != 0 or
                            record["relative_algebraic_residual"] > 1e-8):
                        raise ValueError("fixed-density solve failed its gates")
                    rows.append(dict(process_seconds=seconds,
                        solve_seconds=record["linear_solve_seconds"],
                        setup_seconds=record["preconditioner_setup_seconds"],
                        iterations=record["linear_iterations"],
                        residual=record["relative_algebraic_residual"],
                        l2_error=record["l2_displacement_error"],
                        dofs=record["degrees_of_freedom"],
                        minimum_cut=record["minimum_intersected_quadrature_fraction"]))
                if len({r["iterations"] for r in rows}) != 1:
                    raise ValueError("nonrepeatable iteration counts")
                results[f"p{placement}_{method}"] = dict(runs=rows, median={
                    key: statistics.median(r[key] for r in rows) for key in rows[0]})
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.executable.resolve()), indent=2, allow_nan=False)+"\n")

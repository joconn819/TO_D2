#!/usr/bin/env python3
"""Compare host and portable displacement solvers with assembled Q1 and Q2 controls."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
FIXTURES = {"projection-objective": "objective-portable-cg",
            "projection-bound": "constraint-portable-cg",
            "magnitude-objective": "magnitude-objective-2d",
            "magnitude-bound": "magnitude-2d"}


def variants():
    for degree in (1, 2):
        for op in ("assembled", "matrix_free", "matrix_free_cpu", "matrix_free_portable"):
            if degree == 2 and op not in ("assembled", "matrix_free"):
                continue
            for backend in ("serial", "cuda"):
                if backend == "cuda" and op in ("assembled", "matrix_free_cpu"):
                    continue
                solvers = ["CGJacobi"]
                if op == "matrix_free_cpu":
                    solvers += ["CG", "CGMG"]
                if op == "matrix_free" and backend == "serial":
                    solvers += ["CG"]
                for solver in solvers:
                    yield degree, op, backend, solver


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--backend", choices=["serial", "cuda"])
    parser.add_argument("--serial", type=Path, default=ROOT/"build/repo-serial/projection-bin/topd2")
    parser.add_argument("--cuda", type=Path, default=ROOT/"build/repo-cuda/projection-bin/topd2")
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    for role, fixture in FIXTURES.items():
        for degree, op, backend, solver in variants():
            if args.backend and args.backend != backend:
                continue
            case = json.loads((ROOT/f"cases/elasticity-displacement-{fixture}.json").read_text())
            name = f"{role}-q{degree}-{op}-{solver}-{backend}"
            case.update(name=name, backend=backend, operator_representation=op, linear_solver=solver,
                        discretization=dict(polynomial_degree=degree, kinematics="plane_strain"),
                        solver_options=dict(relative_tolerance=1e-10, maximum_iterations=2000))
            path = args.directory/f"{name}.json"
            path.write_text(json.dumps(case, indent=2)+"\n")
            print(name, flush=True)
            subprocess.run([sys.executable, ROOT/"tools/topd2.py", "run", path,
                            "--executable", getattr(args, backend), "--output-dir", args.directory,
                            "--no-realization"], check=True, stdout=subprocess.DEVNULL, timeout=90)


if __name__ == "__main__":
    main()

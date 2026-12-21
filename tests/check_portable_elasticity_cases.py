#!/usr/bin/env python3
"""Compare generated portable elasticity with assembled direct references."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from density_input import read_vtu_density
from density_grid_3d import read_vtu_density_3d


def read_rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def run(executable, backend, root):
    reports = []
    environment = os.environ.copy()
    environment.update(OMP_NUM_THREADS="1", DEAL_II_NUM_THREADS="1",
                       OPENBLAS_NUM_THREADS="1", KOKKOS_NUM_THREADS="1")
    for dimension, counts in ((2, (8, 4)), (3, (6, 3, 3))):
        mesh = dict(type="generated_rectangle" if dimension == 2 else "generated_box",
                    nx=counts[0], ny=counts[1], width=2., height=1.)
        if dimension == 3:
            mesh.update(nz=counts[2], depth=1.)
        base = dict(name=f"portable-elasticity-{dimension}d", physics="elasticity",
                    benchmark="cantilever", dimension=dimension, mesh=mesh,
                    material=dict(young_modulus=7., poisson_ratio=.3),
                    optimization=dict(iterations=3, volume_fraction=.4,
                                      filter_radius=.4, change_tolerance=0.),
                    solver_options=dict(relative_tolerance=1e-8, maximum_iterations=3000))
        histories, designs = [], []
        for mode in ("assembled", "matrix_free_portable"):
            case = dict(base, operator_representation=mode, backend=backend,
                        linear_solver="SparseDirectUMFPACK" if mode == "assembled" else "CGJacobi")
            case_path = root / f"{dimension}-{mode}.json"
            case_path.write_text(json.dumps(case))
            output = root / f"{dimension}-{mode}"
            subprocess.run([sys.executable, str(ROOT / "tools/topd2.py"), "run", str(case_path),
                            "--executable", str(executable), "--output-dir", str(output)],
                           env=environment, check=True, stdout=subprocess.DEVNULL)
            name = case["name"]
            histories.append(read_rows(output / f"{name}.csv"))
            grid = (read_vtu_density(output / f"{name}.vtu") if dimension == 2
                    else read_vtu_density_3d(output / f"{name}.vtu"))
            planes = (grid.density,) if dimension == 2 else grid.density
            designs.append([value for plane in planes for row in plane for value in row])
        if len(histories[0]) != 4 or len(histories[1]) != 4 or len(designs[0]) != math.prod(counts):
            raise AssertionError("unexpected output size")
        if len(designs[0]) != len(designs[1]):
            raise AssertionError("design sizes differ")
        objective_gap = 0.
        for a, b in zip(*histories):
            if a["iteration"] != b["iteration"]:
                raise AssertionError("history order differs")
            x, y = float(a["compliance"]), float(b["compliance"])
            objective_gap = max(objective_gap, abs(x-y)/max(1., abs(x)))
            if abs(float(b["volume_fraction"])-.4) > 1e-8:
                raise AssertionError("volume bound failed")
        design_gap = max(abs(a-b)
                         for a, b in zip(*designs))
        if not math.isfinite(objective_gap) or objective_gap > 1e-5 or design_gap > 1e-5:
            raise AssertionError(f"reference mismatch {objective_gap}, {design_gap}")
        reports.append(dict(dimension=dimension, objective_relative_gap=objective_gap,
                            design_absolute_gap=design_gap))
    return reports


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--backend", choices=("serial", "cuda"), required=True)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        reports = run(args.executable.resolve(), args.backend, Path(temp))
    result = json.dumps(reports, indent=2) + "\n"
    if args.output:
        args.output.write_text(result)
    print(result, end="")


if __name__ == "__main__":
    main()

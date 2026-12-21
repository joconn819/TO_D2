#!/usr/bin/env python3
"""Run a bounded, matched regularization screen on generated grids."""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from density_input import read_vtu_density
from density_grid_3d import read_vtu_density_3d


def unit_penalty(rho, spacing, method, length):
    volume = float(np.prod(spacing))
    result = 0.
    if method in ("double_well", "phase_field"):
        result += volume / length * float(np.sum(rho**2 * (1-rho)**2))
    if method in ("gradient", "phase_field"):
        for axis, step in enumerate(reversed(spacing)):
            result += .5 * length * volume * float(np.sum(np.diff(rho, axis=axis)**2)) / step**2
    return result


def run(executable, backend, iterations, root):
    if not 1 <= iterations <= 50:
        raise ValueError("iteration budget must be in [1, 50]")
    environment = os.environ.copy()
    environment.update(OMP_NUM_THREADS="1", DEAL_II_NUM_THREADS="1",
                       OPENBLAS_NUM_THREADS="1", KOKKOS_NUM_THREADS="1")
    results = []
    for physics in ("heat", "elasticity"):
        for dim in (2, 3):
            width = 1. if physics == "heat" else 2.
            mesh = dict(type="generated_rectangle" if dim == 2 else "generated_box",
                        nx=8, ny=4, width=width, height=1.)
            spacing = [width/8, 1/4]
            if dim == 3:
                mesh.update(nz=4, depth=1.)
                spacing.append(1/4)
            for method in ("gradient", "double_well", "phase_field"):
                for treatment in ("fixed_low", "fixed_high", "linear"):
                    name = f"{physics}-{dim}d-{method}-{treatment}"
                    weight = .03 if treatment == "fixed_high" else .01
                    optimization = dict(iterations=iterations, volume_fraction=.4,
                        filter_radius=.4, change_tolerance=0.,
                        regularization_type=method, regularization_weight=weight,
                        regularization_length_scale=.2)
                    if treatment == "linear":
                        optimization.update(regularization_weight_final=.03,
                            regularization_continuation_iterations=max(1, iterations//2))
                    case = dict(name=name, physics=physics, dimension=dim, mesh=mesh,
                        benchmark="volume_to_sink" if physics == "heat" else "cantilever",
                        optimizer="OC", optimization=optimization, backend=backend)
                    path = root / (name + ".json")
                    path.write_text(json.dumps(case))
                    output = root / name
                    subprocess.run([sys.executable, str(ROOT / "tools/topd2.py"), "run",
                        str(path), "--executable", str(executable), "--output-dir", str(output)],
                        env=environment, check=True, timeout=60, stdout=subprocess.DEVNULL)
                    with (output / (name + ".csv")).open() as stream:
                        history = list(csv.DictReader(stream))
                    grid = (read_vtu_density if dim == 2 else read_vtu_density_3d)(
                        output / (name + ".vtu"))
                    rho = np.asarray(grid.density)
                    final = history[-1]
                    applied = float(final["regularization_weight"])
                    objective = float(final["objective" if physics == "heat" else "compliance"])
                    penalty = applied * unit_penalty(rho, spacing, method, .2)
                    volume = float(final["volume_fraction"])
                    assert abs(volume-.4) < 1e-6, (name, volume)
                    results.append(dict(physics=physics, dimension=dim, method=method,
                        treatment=treatment, updates=int(final["iteration"]),
                        regularization_weight=applied, objective=objective,
                        regularization=penalty, response=objective-penalty,
                        volume_fraction=volume, gray_fraction=float(final["gray_fraction"]),
                        max_design_change=float(final["max_design_change"])))
    return dict(backend=backend, iteration_budget=iterations, mesh_cells={"2d": 32, "3d": 128},
                length_scale=.2, results=results)


def compare(reference, candidate):
    if reference["iteration_budget"] != candidate["iteration_budget"]:
        raise ValueError("iteration budgets differ")
    if len(reference["results"]) != len(candidate["results"]):
        raise ValueError("result counts differ")
    errors = {}
    for a, b in zip(reference["results"], candidate["results"]):
        for key in ("physics", "dimension", "method", "treatment", "updates"):
            if a[key] != b[key]:
                raise ValueError(f"result key differs: {key}")
        for key in ("response", "objective", "regularization", "gray_fraction",
                    "volume_fraction", "max_design_change"):
            error = abs(a[key] - b[key]) / max(1., abs(a[key]))
            errors[key] = max(errors.get(key, 0.), error)
            if error > 1e-6:
                raise ValueError(f"{key} differs by {error}")
    return errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--backend", choices=("serial", "cuda"), required=True)
    parser.add_argument("--iterations", type=int, default=20)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--compare", type=Path, help="compare against a previous sweep report")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        report = run(args.executable.resolve(), args.backend, args.iterations, Path(directory))
    if args.compare:
        report["comparison_max_scaled_errors"] = compare(json.loads(args.compare.read_text()), report)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Check scheduled regularization against a fixed-weight first update."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from density_input import read_vtu_density
from density_grid_3d import read_vtu_density_3d


def run(executable, backend, root):
    results = {}
    for physics in ("heat", "elasticity"):
        for dim in (2, 3):
            width = 1.0 if physics == "heat" else 2.0
            mesh = dict(type="generated_rectangle" if dim == 2 else "generated_box",
                        nx=8, ny=4, width=width, height=1.0)
            if dim == 3:
                mesh.update(nz=4, depth=1.0)
            for method in ("gradient", "double_well", "phase_field"):
                name = f"{physics}-{dim}d-{method}"
                histories, densities = [], []
                for scheduled in (False, True):
                    optimization = dict(iterations=1, volume_fraction=.4,
                        filter_radius=.4, change_tolerance=0.,
                        regularization_type=method, regularization_weight=.01,
                        regularization_length_scale=.2)
                    if scheduled:
                        optimization.update(regularization_weight_final=.03,
                                            regularization_continuation_iterations=2)
                    case = dict(name=name, physics=physics, dimension=dim, mesh=mesh,
                        benchmark="volume_to_sink" if physics == "heat" else "cantilever",
                        optimizer="OC", optimization=optimization, backend=backend)
                    path = root / (name + ".json")
                    path.write_text(json.dumps(case))
                    out = root / (name + ("-scheduled" if scheduled else "-fixed"))
                    subprocess.run([sys.executable, str(ROOT / "tools/topd2.py"), "run",
                        str(path), "--executable", str(executable), "--output-dir", str(out)],
                        check=True, stdout=subprocess.DEVNULL)
                    with (out / (name + ".csv")).open() as stream:
                        histories.append(list(csv.DictReader(stream)))
                    grid = (read_vtu_density if dim == 2 else read_vtu_density_3d)(
                        out / (name + ".vtu"))
                    densities.append(np.asarray(grid.density))
                assert np.array_equal(densities[0], densities[1]), name
                assert [float(r["regularization_weight"]) for r in histories[0]] == [.01, .01]
                assert np.allclose([float(r["regularization_weight"]) for r in histories[1]], [.01, .02])
                rho = densities[1]
                spacing = [width/8, 1/4] if dim == 2 else [width/8, 1/4, 1/4]
                volume = float(np.prod(spacing))
                penalty = 0.
                if method in ("double_well", "phase_field"):
                    penalty += volume/.2 * float(np.sum(rho**2 * (1-rho)**2))
                if method in ("gradient", "phase_field"):
                    for axis, step in enumerate(reversed(spacing)):
                        penalty += .5*.2*volume*float(np.sum(np.diff(rho, axis=axis)**2))/step**2
                key = "objective" if physics == "heat" else "compliance"
                difference = float(histories[1][-1][key])-float(histories[0][-1][key])
                error = abs(difference - .01*penalty)
                assert error < 2e-7 * max(1., abs(difference)), (name, difference, penalty, error)
                results[name] = dict(objective_difference=difference, absolute_error=error)
                if (physics, dim, method) == ("heat", 2, "phase_field"):
                    case["optimization"]["iterations"] = 3
                    path.write_text(json.dumps(case))
                    out = root / "clamped-schedule"
                    subprocess.run([sys.executable, str(ROOT / "tools/topd2.py"), "run",
                        str(path), "--executable", str(executable), "--output-dir", str(out)],
                        check=True, stdout=subprocess.DEVNULL)
                    with (out / (name + ".csv")).open() as stream:
                        weights = [float(r["regularization_weight"]) for r in csv.DictReader(stream)]
                    assert np.allclose(weights, [.01, .02, .03, .03]), weights
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--backend", choices=("serial", "cuda"), required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        print(json.dumps(run(args.executable.resolve(), args.backend, Path(directory)), indent=2))


if __name__ == "__main__":
    main()

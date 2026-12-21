#!/usr/bin/env python3
"""Check production portable operators against assembled small-grid references."""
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

STACKS = {
    "default": {},
    "ramp_mma": dict(material_interpolation="RAMP", ramp_parameter=2.,
                     ramp_parameter_final=4., ramp_parameter_continuation_iterations=3),
    "robust_phase_mma": dict(design_filter="three_field_projected",
        projection_mode="robust_three_field", projection_threshold_offset=.1,
        projection_beta=2., projection_beta_final=4.,
        projection_beta_continuation_iterations=3,
        regularization_type="phase_field", regularization_weight=.08,
        regularization_length_scale=.2, filter_storage="on_the_fly"),
}


def field(path, dim):
    grid = read_vtu_density(path) if dim == 2 else read_vtu_density_3d(path)
    planes = (grid.density,) if dim == 2 else grid.density
    return [v for plane in planes for row in plane for v in row]


def run(executable, backend, root):
    env = os.environ.copy()
    env.update(OMP_NUM_THREADS="1", DEAL_II_NUM_THREADS="1",
               OPENBLAS_NUM_THREADS="1", KOKKOS_NUM_THREADS="1")
    reports = []
    for physics in ("heat", "elasticity"):
        for dim in (2, 3):
            mesh = dict(type="generated_rectangle" if dim == 2 else "generated_box",
                        nx=8, ny=4, width=2., height=1.)
            if dim == 3:
                mesh.update(nx=6, ny=3, nz=3, depth=1.)
                if physics == "heat":
                    mesh["width"] = 1.
            for stack, options in STACKS.items():
                name = f"{physics}-{dim}d-{stack}"
                optimization = dict(iterations=3, volume_fraction=.4, filter_radius=.4,
                                    move_limit=.1, change_tolerance=0.)
                optimization.update(options)
                base = dict(name=name, physics=physics, dimension=dim, mesh=mesh,
                            benchmark="volume_to_sink" if physics == "heat" else "cantilever",
                            optimizer="OC" if stack == "default" else "MMA",
                            optimization=optimization, backend=backend,
                            solver_options=dict(relative_tolerance=1e-8, maximum_iterations=3000))
                results = []
                for operator, solver in (("assembled", "SparseDirectUMFPACK"),
                                         ("matrix_free_portable", "CGJacobi")):
                    path = root / f"{name}-{operator}.json"
                    path.write_text(json.dumps(dict(base, operator_representation=operator,
                                                    linear_solver=solver)))
                    out = root / f"{name}-{operator}"
                    result = subprocess.run(
                        [sys.executable, str(ROOT / "tools/topd2.py"), "run", str(path),
                         "--executable", str(executable), "--output-dir", str(out)],
                        env=env, text=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
                    if result.returncode:
                        raise RuntimeError(f"{name} {operator}: {result.stderr[-3000:]}")
                    with (out / f"{name}.csv").open(newline="") as stream:
                        history = list(csv.DictReader(stream))
                    results.append((history, field(out / f"{name}.vtu", dim)))
                (a, af), (b, bf) = results
                metric = "objective" if physics == "heat" else "compliance"
                if len(a) != 4 or len(b) != 4 or len(af) != len(bf):
                    raise AssertionError(f"{name} output shape mismatch")
                gap = max(abs(float(x[metric])-float(y[metric])) /
                          max(1., abs(float(x[metric]))) for x, y in zip(a, b))
                field_gap = max(abs(x-y) for x, y in zip(af, bf))
                volume_gap = max(abs(float(x["volume_fraction"])-float(y["volume_fraction"]))
                                 for x, y in zip(a, b))
                if not all(math.isfinite(v) and v <= 2e-5
                           for v in (gap, field_gap, volume_gap)):
                    raise AssertionError(f"{name}: {gap}, {field_gap}, {volume_gap}")
                reports.append(dict(physics=physics, dimension=dim, stack=stack,
                                    objective_relative_gap=gap, density_absolute_gap=field_gap,
                                    volume_absolute_gap=volume_gap))
    return reports


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True, type=Path)
    parser.add_argument("--backend", choices=("serial", "cuda"), required=True)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        result = run(args.executable.resolve(), args.backend, Path(temp))
    text = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()

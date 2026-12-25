#!/usr/bin/env python3
"""Compare bounded optimized adaptive and uniform Q1 design ladders."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from local_transfer_case import projected_step
from patch_indicator_reference import assemble


def native(executable, request, physics, directory):
    path = directory / "request.json"
    path.write_text(json.dumps(request))
    suffix = "-3d" if "nz" in request else ""
    result = subprocess.run([str(executable), f"--local-{physics}-transfer{suffix}", str(path)],
                            check=True, capture_output=True, text=True, timeout=180)
    data = json.loads(result.stdout)
    if not np.isfinite(data["free_residual"]) or data["free_residual"] > 1e-8:
        raise ValueError("native state residual failed")
    return data


def run(executable, directory, dimension):
    results = {}
    for physics in ("heat", "elasticity"):
        elastic = physics == "elasticity"
        material = (dict(young_modulus=1., void_modulus=.001, poisson_ratio=.3)
                    if elastic else dict(conductivity=1., void_conductivity=.001))
        load = dict(vertical_traction=-1.) if elastic else dict(source=1.)
        width, height = (2., 1.) if elastic else (1., 1.)
        for n in ((4, 8, 16) if dimension == 2 else (3, 4, 6)):
            nx, ny = (2*n, n) if elastic and dimension == 2 else (n, n)
            mesh = dict(nx=nx, ny=ny, width=width, height=height, roles=[0]*(nx*ny))
            if dimension == 3:
                mesh.update(nz=n, depth=1., roles=[0]*(nx*ny*n))
            for policy in ("adaptive_patch", "uniform"):
                name = f"{physics}-{nx}x{ny}-{policy}"
                case = dict(schema_version=1, name=name, physics=physics,
                            benchmark=f"local_{physics}_transfer" + ("_3d" if dimension == 3 else ""),
                            mesh=mesh, material=material,
                            load=(dict(vertical_traction=-1., clamp="left", loaded="right")
                                  if elastic else dict(source=1., sink="left")),
                            optimization=dict(iterations=20, volume_fraction=.4,
                                              filter_radius=.38, move_limit=.05),
                            analysis_refinement=dict(schedule=[dict(iteration=0, policy=policy)]),
                            outputs=dict(directory="results"))
                path = directory / (name + ".json")
                path.write_text(json.dumps(case))
                out = directory / name
                subprocess.run([sys.executable, str(ROOT / "tools/topd2.py"), "run", str(path),
                                "--backend", "serial", "--executable", str(executable),
                                "--output-dir", str(out), "--no-realization"],
                               check=True, stdout=subprocess.DEVNULL, timeout=900)
                with (out / (name + ".design.csv")).open() as stream:
                    design = [float(row["design_value"]) for row in csv.DictReader(stream)]
                with (out / (name + ".csv")).open() as stream:
                    history = list(csv.DictReader(stream))
                if len(history) != 21:
                    raise ValueError("incorrect update count")
                request = dict(mesh, **material, **load, design=design, filter_radius=.38)
                common = native(executable, dict(request, policy="uniform"), physics, directory)
                selected = native(executable, dict(request, policy=policy), physics, directory)
                shape = (n, ny, nx) if dimension == 3 else (ny, nx)
                rho = np.array(common["physical_density"]).reshape(shape)
                high, low = 1., .001
                coeff = low + (high-low)*rho**3
                fine = coeff
                for axis in range(dimension):
                    fine = fine.repeat(2, axis=axis)
                lengths = [width, height] + ([1.] if dimension == 3 else [])
                ref = assemble(fine, elastic, lengths, -1. if elastic else 1.)
                independent = float(ref["rhs"] @ ref["u"])
                gap = abs(independent-common["compliance"])/max(1., abs(independent))
                if gap > 2e-7:
                    raise ValueError(f"independent uniform response mismatch {name}: {gap}")
                updated = projected_step(design, common["gradient"], common["volume_gradient"], .4, .05)
                change = max(abs(a-b) for a, b in zip(design, updated))
                if abs(common["volume"]-.4) > 1e-8:
                    raise ValueError("volume target failed")
                results[name] = dict(updates=20, design=design,
                                     selected_compliance=selected["compliance"],
                                     uniform_compliance=common["compliance"],
                                     independent_uniform_compliance=independent,
                                     independent_relative_gap=gap,
                                     uniform_projected_change=change,
                                     selected_last_change=float(history[-1]["max_design_change"]),
                                     uniform_dofs=common["degrees_of_freedom"],
                                     selected_dofs=selected["degrees_of_freedom"])
                print(name, flush=True)
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--dimension", type=int, choices=(2, 3), default=2)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temporary:
        result = run(args.executable.resolve(), Path(temporary), args.dimension)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")

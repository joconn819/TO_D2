#!/usr/bin/env python3
"""Verify regional elasticity objective and volume derivatives and first OC update."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from multiload_cantilever_reference import read_density_vtu, solve_load_case
from worst_case_elasticity_2d import filter_matrix, oc_update, relative_error

ROOT = Path(__file__).resolve().parents[1]


def run(case_path, executable, backend, folder):
    case = json.loads(case_path.read_text())
    case["optimization"]["iterations"] = 1
    local = folder / "case.json"
    local.write_text(json.dumps(case))
    env = os.environ.copy()
    env.update(OMP_NUM_THREADS="1", DEAL_II_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               KOKKOS_NUM_THREADS="1")
    env["LD_LIBRARY_PATH"] = "/home/justin/.local/cuda-13.3/lib64:" + env.get("LD_LIBRARY_PATH", "")
    subprocess.run(["python3", str(ROOT / "tools/topd2.py"), "run", str(local),
                    "--executable", str(executable.resolve()), "--backend", backend,
                    "--output-dir", str(folder)], env=env, check=True, capture_output=True)
    summary = json.loads(next(folder.glob("*.optimization.json")).read_text())
    mesh = case["mesh"]
    nx, ny = mesh["nx"], mesh["ny"]
    dx, dy = mesh["width"] / nx, mesh["height"] / ny
    xx, yy = np.meshgrid((np.arange(nx) + .5) * dx, (np.arange(ny) + .5) * dy)
    active = np.ones((ny, nx), dtype=bool)
    fixed = np.zeros((ny, nx))
    scales = np.ones((ny, nx))
    poisson = np.full((ny, nx), case["material"]["poisson_ratio"])
    for region in case["domain_regions"]:
        bounds = region["bounds"]
        mask = ((xx >= bounds["x"][0]) & (xx < bounds["x"][1]) &
                (yy >= bounds["y"][0]) & (yy < bounds["y"][1]))
        role = region["role"]
        if role != "design":
            active[mask] = False
            fixed[mask] = 1. if role == "nondesign_solid" else case["optimization"]["minimum_density"]
        if "material" in region:
            material = case["material_table"][region["material"]]
            scales[mask] = material["young_modulus"] / case["material"]["young_modulus"]
            poisson[mask] = material["poisson_ratio"]
    mask = active.ravel()
    w, area = filter_matrix(case)
    fraction = case["optimization"]["volume_fraction"]
    x = np.full(mask.sum(), fraction)
    def physical(design):
        full = fixed.ravel().copy()
        full[mask] = design
        rho = w @ full
        rho[~mask] = fixed.ravel()[~mask]
        return rho.reshape(ny, nx)
    def response(design, gradient=False):
        return solve_load_case(case, case["load"], physical(design), scales, poisson,
                               return_gradient=gradient)
    def volume(design):
        return float(physical(design)[active].sum() * area)
    result = response(x, True)
    physical_gradient = result["gradient"].ravel().copy()
    physical_gradient[~mask] = 0
    gradient = (w.T @ physical_gradient)[mask]
    volume_gradient = (w.T @ (mask.astype(float) * area))[mask]
    target = fraction * mask.sum() * area - (volume(x) - x @ volume_gradient)
    updated = oc_update(x, gradient, volume_gradient, fraction,
                        case["optimization"]["move_limit"], target)
    actual = read_density_vtu(next(folder.glob("*.vtu")), case)
    density_error = float(np.max(np.abs(physical(updated) - actual)))
    direction = np.random.default_rng(14).normal(size=x.size)
    direction /= np.linalg.norm(direction)
    h = 1e-5
    fd = (response(x + h * direction)["compliance"] - response(x - h * direction)["compliance"]) / (2*h)
    vfd = (volume(x + h * direction) - volume(x - h * direction)) / (2*h)
    objective_error = relative_error(float(gradient @ direction), fd)
    volume_error = relative_error(float(volume_gradient @ direction), vfd)
    initial_error = relative_error(summary["initial_objective"], result["compliance"])
    final = solve_load_case(case, case["load"], actual, scales, poisson)["compliance"]
    final_error = relative_error(summary["final_objective"], final)
    assert density_error < 2e-6 and objective_error < 3e-5 and volume_error < 3e-5
    assert initial_error < 1e-7 and final_error < 1e-6
    assert abs(summary["volume_fraction"] - fraction) < 1e-9
    return dict(backend=backend, design_cells=int(mask.sum()), density_max_error=density_error,
                objective_gradient_fd_relative_error=objective_error,
                volume_gradient_fd_relative_error=volume_error,
                initial_relative_error=initial_error, final_relative_error=final_error)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--serial", type=Path, required=True)
    parser.add_argument("--cuda", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    results = []
    with tempfile.TemporaryDirectory() as tmp:
        for name in ("elasticity-domain-regions-2d", "elasticity-named-materials-2d"):
            for backend, exe in (("serial", args.serial), ("cuda", args.cuda)):
                if exe:
                    folder = Path(tmp) / (name + "-" + backend)
                    folder.mkdir()
                    result = run(ROOT / ("cases/" + name + ".json"), exe, backend, folder)
                    results.append(dict(case=name, **result))
    report = json.dumps(results, indent=2) + "\n"
    if args.output:
        args.output.write_text(report)
    print(report, end="")


if __name__ == "__main__":
    main()

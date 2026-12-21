#!/usr/bin/env python3
"""Check worst-case compliance and the first OC update against independent Q1 solves."""
import argparse
import copy
import json
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.sparse import coo_matrix
from scipy.spatial import cKDTree

from multiload_cantilever_reference import read_density_vtu, solve_load_case

ROOT = Path(__file__).resolve().parents[1]


def filter_matrix(case):
    mesh = case["mesh"]
    nx, ny = mesh["nx"], mesh["ny"]
    dx, dy = mesh["width"] / nx, mesh["height"] / ny
    radius = case["optimization"]["filter_radius"]
    if radius <= 0:
        raise ValueError("this reference requires a positive filter radius")
    points = np.array([((i + .5) * dx, (j + .5) * dy)
                       for j in range(ny) for i in range(nx)])
    rows, cols, values = [], [], []
    for row, neighbors in enumerate(cKDTree(points).query_ball_point(points, radius)):
        weights = np.maximum(0., radius - np.linalg.norm(points[neighbors] - points[row], axis=1))
        weights /= weights.sum()
        rows.extend([row] * len(neighbors))
        cols.extend(neighbors)
        values.extend(weights)
    return coo_matrix((values, (rows, cols)), shape=(nx * ny, nx * ny)).tocsr(), dx * dy


def oc_update(design, gradient, volume_gradient, fraction, move, target_volume=None):
    def trial(multiplier):
        return np.clip(design * np.sqrt(np.maximum(-gradient, 1e-30) /
                                        (multiplier * volume_gradient)),
                       np.maximum(.001, design - move), np.minimum(1., design + move))
    lower, upper = 0., 1.
    target = fraction * volume_gradient.sum() if target_volume is None else target_volume
    while trial(upper) @ volume_gradient > target:
        upper *= 2
    for _ in range(80):
        mid = (lower + upper) / 2
        if trial(mid) @ volume_gradient > target:
            lower = mid
        else:
            upper = mid
    return trial((lower + upper) / 2)


def relative_error(a, b):
    return abs(a - b) / max(abs(b), 1e-20)


def check_case(case, executable, backend, folder):
    case = copy.deepcopy(case)
    case["optimization"]["iterations"] = 1
    path = folder / "case.json"
    path.write_text(json.dumps(case))
    env = os.environ.copy()
    env.update(OMP_NUM_THREADS="1", DEAL_II_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               KOKKOS_NUM_THREADS="1")
    cuda_lib = "/home/justin/.local/cuda-13.3/lib64"
    env["LD_LIBRARY_PATH"] = cuda_lib + ":" + env.get("LD_LIBRARY_PATH", "")
    subprocess.run(["python3", str(ROOT / "tools/topd2.py"), "run", str(path),
                    "--executable", str(executable.resolve()), "--backend", backend,
                    "--output-dir", str(folder)], env=env, check=True, capture_output=True)
    summary = json.loads(next(folder.glob("*.optimization.json")).read_text())
    assert summary["load_case_aggregation"] == case["load"]["aggregation"]
    w, area = filter_matrix(case)
    nx, ny = case["mesh"]["nx"], case["mesh"]["ny"]
    fraction = case["optimization"]["volume_fraction"]
    x = np.full(nx * ny, fraction)
    rho = (w @ x).reshape(ny, nx)
    responses = [solve_load_case(case, load, rho, return_gradient=True)
                 for load in case["load"]["cases"]]
    compliances = np.array([r["compliance"] for r in responses])
    worst = case["load"]["aggregation"] == "worst_case"
    winner = int(np.argmax(compliances))
    weights = np.eye(len(responses))[winner] if worst else np.array(
        [load["weight"] for load in case["load"]["cases"]])
    objective = float(weights @ compliances)
    gradient = w.T @ sum(weight * r["gradient"].ravel()
                         for weight, r in zip(weights, responses))
    volume_gradient = w.T @ np.full(nx * ny, area)
    updated = oc_update(x, gradient, volume_gradient, fraction, case["optimization"]["move_limit"])
    predicted = w @ updated
    actual = read_density_vtu(next(folder.glob("*.vtu")), case).ravel()
    final = [solve_load_case(case, load, actual.reshape(ny, nx))["compliance"]
             for load in case["load"]["cases"]]
    final_objective = max(final) if worst else float(weights @ final)
    direction = np.random.default_rng(29).normal(size=x.size)
    direction /= np.linalg.norm(direction)
    step = 1e-5
    def evaluate(design):
        density = (w @ design).reshape(ny, nx)
        values = [solve_load_case(case, load, density)["compliance"] for load in case["load"]["cases"]]
        return max(values) if worst else float(weights @ values)
    fd = (evaluate(x + step * direction) - evaluate(x - step * direction)) / (2 * step)
    # Equal loads have identical gradients, so the directional derivative is well defined.
    fd_error = relative_error(float(gradient @ direction), fd)
    density_error = float(np.max(np.abs(predicted - actual)))
    initial_error = relative_error(summary["initial_objective"], objective)
    final_error = relative_error(summary["final_objective"], final_objective)
    volume_error = abs(summary["volume_fraction"] - fraction)
    assert initial_error < 1e-7 and final_error < 1e-6
    assert density_error < 2e-6 and fd_error < 2e-5 and volume_error < 1e-10
    return dict(backend=backend, winner=winner, initial_compliances=compliances.tolist(),
                initial_relative_error=initial_error, final_relative_error=final_error,
                density_max_error=density_error, gradient_fd_relative_error=fd_error,
                volume_error=volume_error)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--serial", type=Path, required=True)
    parser.add_argument("--cuda", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    base = json.loads((ROOT / "cases/elasticity-worst-case-cantilever-2d.json").read_text())
    variants = {"upper": copy.deepcopy(base), "lower": copy.deepcopy(base),
                "tie": copy.deepcopy(base), "weighted": copy.deepcopy(base)}
    variants["lower"]["load"]["cases"][0]["vertical_traction"] = -.5
    variants["lower"]["load"]["cases"][1]["vertical_traction"] = -1.3
    variants["tie"]["load"]["cases"][1] = dict(variants["tie"]["load"]["cases"][0], name="duplicate")
    variants["weighted"]["load"]["aggregation"] = "weighted_sum"
    results = {}
    with tempfile.TemporaryDirectory() as tmp:
        for name, case in variants.items():
            results[name] = []
            for backend, executable in (("serial", args.serial), ("cuda", args.cuda)):
                if executable is None:
                    continue
                folder = Path(tmp) / (name + "-" + backend)
                folder.mkdir()
                results[name].append(check_case(case, executable, backend, folder))
    report = json.dumps(results, indent=2) + "\n"
    if args.output:
        args.output.write_text(report)
    print(report, end="")


if __name__ == "__main__":
    main()

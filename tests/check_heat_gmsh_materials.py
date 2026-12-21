#!/usr/bin/env python3
"""Verify named conductivity on a structured imported heat fixture."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from density_input import read_vtu_density


def reference(case, density, refinement):
    # Physical group layout of structured-roles-3x2-v2.msh.
    groups = np.repeat(np.repeat(np.array([["design", "solid", "void"],
                                           ["void", "design", "solid"]]),
                                 2**refinement, axis=0), 2**refinement, axis=1)
    ny, nx = density.shape
    assert groups.shape == density.shape
    scales = np.ones_like(density)
    for region in case["domain_regions"]:
        if "material" in region:
            scales[groups == region["physical_group"]] = (
                case["material_table"][region["material"]]["thermal_conductivity"] /
                case["material"]["thermal_conductivity"])
    hx, hy = case["mesh"]["width"]/nx, case["mesh"]["height"]/ny
    corners = ((0, 0), (1, 0), (0, 1), (1, 1))
    element = np.zeros((4, 4))
    for xi in (.5-.5/math.sqrt(3), .5+.5/math.sqrt(3)):
        for eta in (.5-.5/math.sqrt(3), .5+.5/math.sqrt(3)):
            grad = np.array([[(1 if x else -1)*(eta if y else 1-eta)/hx,
                              (1 if y else -1)*(xi if x else 1-xi)/hy]
                             for x, y in corners])
            element += grad @ grad.T * hx*hy/4
    size = (nx+1)*(ny+1)
    rows, cols, data = [], [], []
    rhs = np.zeros(size)
    opt = case["optimization"]
    floor, power = opt["minimum_conductivity_ratio"], opt["penalty"]
    for y in range(ny):
        for x in range(nx):
            nodes = np.array([(y+dy)*(nx+1)+x+dx for dx, dy in corners])
            k = case["material"]["thermal_conductivity"] * scales[y, x] * (
                floor + (1-floor)*density[y, x]**power)
            rows.extend(np.repeat(nodes, 4))
            cols.extend(np.tile(nodes, 4))
            data.extend((k*element).ravel())
            rhs[nodes] += case["load"]["heat_source"]*hx*hy/4
    matrix = coo_matrix((data, (rows, cols)), shape=(size, size)).tocsr()
    free = np.array([i for i in range(size) if i % (nx+1) != 0])
    state = np.zeros(size)
    state[free] = spsolve(matrix[free][:, free], rhs[free])
    return float(rhs @ state)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--backend", choices=("serial", "cuda"), required=True)
    args = parser.parse_args()
    base = json.loads((ROOT / "cases/heat-gmsh-materials-2d.json").read_text())
    results = {}
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        base["mesh"]["file"] = os.path.relpath(
            (ROOT / "tests/fixtures/gmsh/structured-roles-3x2-v2.msh"), root)
        for refinement in (0, 1):
            for optimizer in ("OC", "MMA"):
                histories = []
                for operator in ("assembled", "matrix_free_portable"):
                    case = json.loads(json.dumps(base))
                    case["name"] = "heat-material-test"
                    case["mesh"]["refinement_level"] = refinement
                    case["optimizer"] = optimizer
                    case["operator_representation"] = operator
                    if operator == "matrix_free_portable":
                        case["linear_solver"] = "CGJacobi"
                    path = root / "case.json"
                    path.write_text(json.dumps(case))
                    output = root / f"{refinement}-{optimizer}-{operator}"
                    subprocess.run([sys.executable, str(ROOT / "tools/topd2.py"), "run",
                        str(path), "--executable", str(args.executable.resolve()),
                        "--backend", args.backend, "--output-dir", str(output)],
                        check=True, stdout=subprocess.DEVNULL)
                    with (output / "heat-material-test.csv").open() as stream:
                        history = [float(r["objective"]) for r in csv.DictReader(stream)]
                    resolved = json.loads((output / "heat-material-test.resolved.json").read_text())
                    density = np.asarray(read_vtu_density(output / "heat-material-test.vtu").density)
                    independent = reference(resolved, density, refinement)
                    gap = abs(independent-history[-1])/abs(independent)
                    assert gap < 2e-6, (refinement, optimizer, operator, independent, history[-1])
                    histories.append(history)
                    results[f"{refinement}-{optimizer}-{operator}"] = gap
                assert np.allclose(histories[0], histories[1], rtol=2e-7)
    print(json.dumps(results, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Check named thermal materials against uniform scaling and backend-independent controls."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def run(case, executable, backend, root, name):
    path = root / (name + ".json")
    path.write_text(json.dumps(dict(case, name=name)))
    out = root / name
    subprocess.run([sys.executable, str(ROOT / "tools/topd2.py"), "run", str(path),
                    "--executable", str(executable), "--backend", backend,
                    "--output-dir", str(out)], check=True, stdout=subprocess.DEVNULL)
    with (out / (name + ".csv")).open() as stream:
        rows = list(csv.DictReader(stream))
    return [float(row["objective"]) for row in rows], out


def check_independent_reference(case, output, expected):
    import numpy as np
    from scipy.sparse.linalg import spsolve
    sys.path.insert(0, str(ROOT / "benchmarks"))
    sys.path.insert(0, str(ROOT / "realization"))
    from heat_uniform_square_center_sink_reference import _assemble
    from density_input import read_vtu_density
    density = np.asarray(read_vtu_density(output / "heterogeneous.vtu").density)
    ny, nx = density.shape
    scales = np.ones((ny, nx))
    for region in case["domain_regions"]:
        if "material" not in region:
            continue
        bounds = region["bounds"]
        x0, x1 = (round(x * nx) for x in bounds["x"])
        y0, y1 = (round(y * ny) for y in bounds["y"])
        scales[y0:y1, x0:x1] = case["material_table"][region["material"]]["thermal_conductivity"]
    matrix, rhs = _assemble(nx, ny, density, scales)
    patch = case["load"]["sink"]
    lower = patch["center_y"] - patch["width_y"] / 2
    upper = patch["center_y"] + patch["width_y"] / 2
    faces = [y for y in range(ny) if lower <= (y + 0.5) / ny <= upper]
    sink = sorted({node * (nx + 1) for y in faces for node in (y, y + 1)})
    free = np.setdiff1d(np.arange(rhs.size), sink)
    state = np.zeros(rhs.size)
    state[free] = spsolve(matrix[free][:, free], rhs[free])
    actual = float(rhs @ state)
    assert math.isclose(actual, expected, rel_tol=2e-6), (actual, expected)
    return abs(actual - expected) / abs(expected)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True, type=Path)
    parser.add_argument("--backend", required=True, choices=("serial", "cuda"))
    parser.add_argument("--reference", action="store_true",
                        help="also compare with independent NumPy/SciPy Q1 assembly")
    args = parser.parse_args()
    base = json.loads((ROOT / "cases/heat-named-materials-2d.json").read_text())
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        for optimizer in ("OC", "MMA", "GCMMA"):
            uniform = json.loads(json.dumps(base))
            uniform["optimizer"] = optimizer
            uniform["material"]["thermal_conductivity"] = 2.0
            uniform.pop("material_table")
            uniform["domain_regions"] = [
                {"name": "alloy", "role": "design",
                 "bounds": {"x": [0.0, 0.75], "y": [0.0, 1.0]}},
                {"name": "attachment", "role": "nondesign_solid",
                 "bounds": {"x": [0.75, 1.0], "y": [0.0, 1.0]}}]
            named = json.loads(json.dumps(uniform))
            named["material"]["thermal_conductivity"] = 1.0
            named["material_table"] = {"twice": {"thermal_conductivity": 2.0}}
            for region in named["domain_regions"]:
                region["material"] = "twice"
            a, _ = run(uniform, args.executable, args.backend, root, optimizer + "-uniform")
            b, out = run(named, args.executable, args.backend, root, optimizer + "-named")
            assert len(a) == len(b) == 21
            assert all(math.isclose(x, y, rel_tol=2e-7) for x, y in zip(a, b)), (optimizer, a, b)
            region_map = json.loads((out / (optimizer + "-named.domain-regions.json")).read_text())
            assert region_map["region_materials"]["alloy"] == "twice"
        heterogeneous, output = run(base, args.executable, args.backend, root, "heterogeneous")
        assert heterogeneous[-1] < heterogeneous[0]
        portable = json.loads(json.dumps(base))
        portable["operator_representation"] = "matrix_free_portable"
        portable["linear_solver"] = "CGJacobi"
        portable_history, _ = run(portable, args.executable, args.backend, root, "portable")
        assert all(math.isclose(x, y, rel_tol=2e-7) for x, y in zip(heterogeneous, portable_history))
        if args.reference:
            gap = check_independent_reference(base, output, heterogeneous[-1])
            print("independent final compliance relative gap", gap)
    print("named heat material checks passed", args.backend)


if __name__ == "__main__":
    main()

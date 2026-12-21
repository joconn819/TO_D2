#!/usr/bin/env python3
"""Verify generated 3D regional materials against uniform and independent Q1 controls."""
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
    key = "objective" if case["physics"] == "heat" else "compliance"
    return [float(row[key]) for row in rows], out


def reference(case, output, expected):
    import numpy as np
    sys.path.insert(0, str(ROOT / "benchmarks"))
    sys.path.insert(0, str(ROOT / "realization"))
    from density_grid_3d import read_vtu_density_3d
    density = np.asarray(read_vtu_density_3d(output / "heterogeneous.vtu").density)
    nz, ny, nx = density.shape
    scales = np.ones_like(density)
    mesh = case["mesh"]
    prop = "thermal_conductivity" if case["physics"] == "heat" else "young_modulus"
    for region in case["domain_regions"]:
        if "material" not in region:
            continue
        bounds = region["bounds"]
        x0, x1 = (round(x / mesh["width"] * nx) for x in bounds["x"])
        y0, y1 = (round(y / mesh["height"] * ny) for y in bounds["y"])
        z0, z1 = (round(z / mesh["depth"] * nz) for z in bounds["z"])
        scales[z0:z1, y0:y1, x0:x1] = (
            case["material_table"][region["material"]][prop] / case["material"][prop])
    if case["physics"] == "heat":
        from heat_volume_to_sink_3d_reference import solve
        result = solve(case, density, material_scales=scales)
        actual = result["thermal_compliance"]
    else:
        from elasticity_3d_q1_reference import solve
        result = solve(case, density, material_scales=scales)
        actual = result["compliance"]
    assert result["relative_free_residual"] < 1e-9, result
    assert math.isclose(actual, expected, rel_tol=2e-6), (actual, expected)
    return abs(actual - expected) / abs(expected)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--physics", required=True, choices=("heat", "elasticity"))
    p.add_argument("--executable", required=True, type=Path)
    p.add_argument("--backend", required=True, choices=("serial", "cuda"))
    p.add_argument("--reference", action="store_true")
    args = p.parse_args()
    base = json.loads((ROOT / f"cases/{args.physics}-named-materials-3d.json").read_text())
    prop = "thermal_conductivity" if args.physics == "heat" else "young_modulus"
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        for optimizer in ("OC", "MMA"):
            uniform = json.loads(json.dumps(base))
            uniform["optimizer"] = optimizer
            uniform["material"][prop] = 2.
            uniform.pop("material_table")
            uniform["domain_regions"] = []
            named = json.loads(json.dumps(uniform))
            named["material"][prop] = 1.
            named["material_table"] = {"twice": dict(named["material"], **{prop: 2.})}
            named["material_table"]["twice"].pop("young_modulus" if args.physics == "heat" else "thermal_conductivity", None)
            named["material_table"]["twice"].pop("poisson_ratio", None) if args.physics == "heat" else None
            named["domain_regions"] = [
                {"name": "all", "role": "design", "material": "twice",
                 "bounds": {"x": [0., base["mesh"]["width"]], "y": [0., base["mesh"]["height"]],
                            "z": [0., base["mesh"]["depth"]]}}]
            a, _ = run(uniform, args.executable, args.backend, root, optimizer + "-uniform")
            b, _ = run(named, args.executable, args.backend, root, optimizer + "-named")
            assert len(a) == len(b) and all(math.isclose(x, y, rel_tol=2e-7) for x, y in zip(a, b)), optimizer
        history, output = run(base, args.executable, args.backend, root, "heterogeneous")
        assert history[-1] < history[0]
        portable = json.loads(json.dumps(base))
        portable["operator_representation"] = "matrix_free_portable"
        portable["linear_solver"] = "CGJacobi"
        other, _ = run(portable, args.executable, args.backend, root, "portable")
        assert all(math.isclose(x, y, rel_tol=2e-7) for x, y in zip(history, other))
        if args.reference:
            print("independent final relative gap", reference(base, output, history[-1]))
    print("named 3D material checks passed", args.physics, args.backend)


if __name__ == "__main__":
    main()

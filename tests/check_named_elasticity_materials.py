#!/usr/bin/env python3
"""Check 2D named elastic materials against uniform and independent controls."""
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
    return [float(row["compliance"]) for row in rows], out


def reference(case, output, expected):
    import numpy as np
    sys.path.insert(0, str(ROOT / "benchmarks"))
    sys.path.insert(0, str(ROOT / "realization"))
    from multiload_cantilever_reference import read_density_vtu, solve_load_case
    density = read_density_vtu(output / "heterogeneous.vtu", case)
    ny, nx = density.shape
    width, height = case["mesh"]["width"], case["mesh"]["height"]
    scales = np.ones((ny, nx))
    for region in case["domain_regions"]:
        if "material" not in region:
            continue
        x0, x1 = (round(x / width * nx) for x in region["bounds"]["x"])
        y0, y1 = (round(y / height * ny) for y in region["bounds"]["y"])
        scales[y0:y1, x0:x1] = (
            case["material_table"][region["material"]]["young_modulus"] /
            case["material"]["young_modulus"])
    solved = solve_load_case(case, case["load"], density, scales)
    actual = solved["compliance"]
    assert math.isclose(actual, expected, rel_tol=2e-6), (actual, expected)
    assert solved["relative_free_residual"] < 1e-9
    return abs(actual - expected) / abs(expected)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True, type=Path)
    parser.add_argument("--backend", required=True, choices=("serial", "cuda"))
    parser.add_argument("--reference", action="store_true")
    args = parser.parse_args()
    base = json.loads((ROOT / "cases/elasticity-named-materials-2d.json").read_text())
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        for optimizer in ("OC", "MMA", "GCMMA"):
            uniform = json.loads(json.dumps(base))
            uniform["optimizer"] = optimizer
            uniform["material"]["young_modulus"] = 2.
            uniform.pop("material_table")
            for region in uniform["domain_regions"]:
                region.pop("material", None)
            named = json.loads(json.dumps(uniform))
            named["material"]["young_modulus"] = 1.
            named["material_table"] = {"twice": {"young_modulus": 2., "poisson_ratio": .3}}
            for region in named["domain_regions"]:
                if region["role"] != "nondesign_void":
                    region["material"] = "twice"
            # Cover the full domain so the default void floor scales equally.
            # Keep-outs cannot have a material, so omit the keep-out in this control.
            uniform["domain_regions"] = [r for r in uniform["domain_regions"] if r["role"] != "nondesign_void"]
            named["domain_regions"] = [r for r in named["domain_regions"] if r["role"] != "nondesign_void"]
            covered = [(r["bounds"]["x"], r["bounds"]["y"]) for r in named["domain_regions"]]
            # Assign the remaining design cells to the same material using
            # nonoverlapping cell-aligned rectangles.
            nx, ny = uniform["mesh"]["nx"], uniform["mesh"]["ny"]
            width, height = uniform["mesh"]["width"], uniform["mesh"]["height"]
            for y in range(ny):
                for x in range(nx):
                    cx, cy = (x + .5) * width / nx, (y + .5) * height / ny
                    if any(a[0] <= cx <= a[1] and b[0] <= cy <= b[1] for a, b in covered):
                        continue
                    region = {"name": f"cell_{x}_{y}", "role": "design",
                              "bounds": {"x": [x * width / nx, (x+1) * width / nx],
                                         "y": [y * height / ny, (y+1) * height / ny]}}
                    uniform["domain_regions"].append(region)
                    named["domain_regions"].append(dict(region, material="twice"))
            a, _ = run(uniform, args.executable, args.backend, root, optimizer + "-uniform")
            b, out = run(named, args.executable, args.backend, root, optimizer + "-named")
            assert len(a) == len(b) == 21
            assert all(math.isclose(x, y, rel_tol=2e-7) for x, y in zip(a, b)), optimizer
            region_map = json.loads((out / (optimizer + "-named.domain-regions.json")).read_text())
            assert region_map["region_materials"]["fixed_core"] == "twice"
        history, out = run(base, args.executable, args.backend, root, "heterogeneous")
        assert history[-1] < history[0]
        portable = json.loads(json.dumps(base))
        portable["operator_representation"] = "matrix_free_portable"
        portable["linear_solver"] = "CGJacobi"
        portable_history, _ = run(portable, args.executable, args.backend, root, "portable")
        assert all(math.isclose(x, y, rel_tol=2e-7) for x, y in zip(history, portable_history))
        if args.reference:
            print("independent final compliance relative gap", reference(base, out, history[-1]))
    print("named elasticity material checks passed", args.backend)


if __name__ == "__main__":
    main()

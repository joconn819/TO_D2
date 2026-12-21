#!/usr/bin/env python3
"""Check assembled 3D regional Poisson ratios against independent Q1."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "benchmarks"), str(ROOT / "realization")]
from density_grid_3d import read_vtu_density_3d
from elasticity_3d_q1_reference import solve
from regional_solid_q1 import regional_fields
from compare_elasticity_operator import compare


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--backend", choices=("serial", "cuda"), required=True)
    parser.add_argument("--operator", choices=("assembled", "matrix_free_portable"), default="assembled")
    args = parser.parse_args()
    base = json.loads((ROOT / "cases/elasticity-variable-poisson-3d.json").read_text())
    results = {}
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        for optimizer in ("OC", "MMA"):
            case = json.loads(json.dumps(base))
            case["operator_representation"] = args.operator
            if args.operator == "matrix_free_portable":
                case["linear_solver"] = "CGJacobi"
            case["optimizer"] = optimizer
            if optimizer != "OC":
                case.pop("realization")
            name = "variable-nu-" + optimizer
            case["name"] = name
            path = root / (name + ".json")
            path.write_text(json.dumps(case))
            out = root / name
            subprocess.run([sys.executable, str(ROOT / "tools/topd2.py"), "run", str(path),
                            "--executable", str(args.executable), "--backend", args.backend,
                            "--output-dir", str(out)], check=True, stdout=subprocess.DEVNULL)
            resolved = json.loads((out / (name + ".resolved.json")).read_text())
            density = np.asarray(read_vtu_density_3d(out / (name + ".vtu")).density)
            scales, _, names = regional_fields(resolved)
            poisson = np.full(density.shape, resolved["material"]["poisson_ratio"])
            for material, properties in resolved["material_table"].items():
                poisson[names == material] = properties["poisson_ratio"]
            with (out / (name + ".csv")).open() as stream:
                expected = float(list(csv.DictReader(stream))[-1]["compliance"])
            reference = solve(resolved, density, material_scales=scales, material_poisson=poisson)
            gap = abs(reference["compliance"] - expected) / abs(expected)
            assert gap < 2e-6, (optimizer, gap, reference, expected)
            assert reference["relative_free_residual"] < 1e-9
            entry = {"relative_compliance_gap": gap, "native_compliance": expected}
            if args.operator == "matrix_free_portable":
                difference, control = compare(case, root, args.executable, args.backend, density,
                    lambda path, _: read_vtu_density_3d(path).density)
                assert abs(control - expected) / abs(control) < 2e-6
                entry["assembled_density_max_difference"] = difference
            if optimizer == "OC":
                solid = json.loads((out / (name + ".reanalysis.json")).read_text())
                record = json.loads((out / (name + ".realization.json")).read_text())
                mask_path = out / record["mask_artifact"]["file"]
                mask = np.frombuffer(mask_path.read_bytes(), dtype=np.uint8).reshape(density.shape).astype(bool)
                independent = solve(resolved, np.ones(mask.shape), material_scales=scales,
                                    material_poisson=poisson, solid_mask=mask)["compliance"]
                actual = solid["metrics"]["compliance"]
                solid_gap = abs(independent-actual)/abs(independent)
                assert solid_gap < 1e-9, (independent, actual)
                entry.update(solid_compliance=actual, solid_reference_relative_gap=solid_gap)
            results[optimizer] = entry
    print(json.dumps(results, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()

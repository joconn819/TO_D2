#!/usr/bin/env python3
"""Check assembled 2D regional Poisson ratios against independent Q1."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "benchmarks"), str(ROOT / "realization")]
from multiload_cantilever_reference import read_density_vtu, solve_load_case
from regional_solid_q1 import regional_fields
from compare_elasticity_operator import compare


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--backend", choices=("serial", "cuda"), required=True)
    parser.add_argument("--operator", choices=("assembled", "matrix_free_portable"), default="assembled")
    args = parser.parse_args()
    base = json.loads((ROOT / "cases/elasticity-variable-poisson-2d.json").read_text())
    results = {}
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        for optimizer in ("OC", "MMA", "GCMMA"):
            case = json.loads(json.dumps(base))
            case["operator_representation"] = args.operator
            if args.operator == "matrix_free_portable":
                case["linear_solver"] = "CGJacobi"
            case["optimizer"] = optimizer
            case["realization"]["enabled"] = optimizer == "OC"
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
            density = read_density_vtu(out / (name + ".vtu"), resolved)
            scales, _, names = regional_fields(resolved)
            poisson = np.full(density.shape, resolved["material"]["poisson_ratio"])
            for material, properties in resolved["material_table"].items():
                poisson[names == material] = properties["poisson_ratio"]
            with (out / (name + ".csv")).open() as stream:
                history = list(csv.DictReader(stream))
            expected = float(history[-1]["compliance"])
            reference = solve_load_case(resolved, resolved["load"], density, scales, poisson)
            gap = abs(reference["compliance"] - expected) / abs(expected)
            assert gap < 2e-6, (optimizer, gap, reference, expected)
            assert reference["relative_free_residual"] < 1e-9
            entry = {"relative_compliance_gap": gap, "native_compliance": expected}
            if args.operator == "matrix_free_portable":
                difference, control = compare(case, root, args.executable, args.backend, density,
                    lambda path, _: read_density_vtu(path, resolved))
                assert abs(control - expected) / abs(control) < 2e-6
                entry["assembled_density_max_difference"] = difference
            if optimizer == "OC":
                solid = json.loads((out / (name + ".reanalysis.json")).read_text())
                assert solid["metrics"]["relative_free_residual"] < 1e-8
                assert set(solid["retained_cells_by_material"]) == {"alloy", "core", "default"}
                profile = json.loads((out / (name + ".profile.json")).read_text())
                mask = np.asarray(profile["mask"], dtype=bool)
                independent_solid = solve_load_case(resolved, resolved["load"],
                    np.ones(mask.shape), scales, poisson, solid_mask=mask)["compliance"]
                solid_gap = abs(independent_solid - solid["metrics"]["compliance"]) / abs(independent_solid)
                assert solid_gap < 1e-9, (independent_solid, solid)
                entry["solid_compliance"] = solid["metrics"]["compliance"]
                entry["solid_reference_relative_gap"] = solid_gap
            results[optimizer] = entry
    print(json.dumps(results, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()

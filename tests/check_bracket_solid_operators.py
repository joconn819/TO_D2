#!/usr/bin/env python3
"""Compare portable and assembled sharp Q1 solves on matched imported L-brackets."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"tools"))
from case_config import load_case


def solve(exe, case, mask, operator, solver, kinematics, invalid=False):
    mesh = case["mesh"]
    command = [str(exe.resolve()), "--gmsh-elasticity-solid-reanalysis",
               str(ROOT/"cases"/mesh["file"]), "--retained-cell-mask-csv", str(mask),
               "--clamp-boundary-physical-id", str(mesh["gmsh_clamp_boundary_id"]),
               "--load-boundary-physical-id", str(mesh["gmsh_load_boundary_id"]),
               "--vertical-resultant", str(case["load"]["vertical_resultant"]),
               "--young-modulus", str(case["material"]["young_modulus"]),
               "--poisson-ratio", str(case["material"]["poisson_ratio"]),
               "--kinematics", kinematics, "--operator-representation", operator,
               "--linear-solver", solver, "--solver-tolerance", "1e-10",
               "--solver-max-iterations", "4000"]
    if mesh.get("gmsh_elastic_materials"):
        command += ["--gmsh-elastic-materials-json", json.dumps(mesh["gmsh_elastic_materials"])]
    proc = subprocess.run(command, capture_output=True, text=True, timeout=90)
    if invalid:
        if proc.returncode == 0 or "matrix-free solid reanalysis requires" not in proc.stderr:
            raise AssertionError(f"wrong rejection for {solver}: {proc.stderr}")
        return
    if proc.returncode:
        raise RuntimeError(proc.stderr + proc.stdout)
    report = json.loads(proc.stdout)
    actual = "assembled" if operator == "assembled" else "matrix_free_portable"
    if report["operator_representation"] != actual or report["solver_iterations"] < 1:
        raise AssertionError("wrong operator or missing iteration count")
    if not (report["relative_free_residual"] < 1e-8 and
            report["relative_vertical_force_imbalance"] < 1e-8 and
            report["stress_sample_count"] == 4*report["retained_cells"]):
        raise AssertionError(report)
    return report


def check(exe, directory, optimized=None):
    name = "l-bracket-40x40-regional-realization"
    regional = load_case(ROOT/"cases"/(name+".json"))
    mask = ROOT/"docs/assets/data/gmsh-bracket-solid-materials-20261221/serial"/(name+".solid-mask.csv")
    homogeneous = load_case(ROOT/"cases/l-bracket-40x40-realization.json")
    full = directory/"full.csv"
    full.write_text("active_cell_index,retained\n"+"".join(f"{i},1\n" for i in range(1024)))
    cases = [("full", homogeneous, full, "plane_stress"),
             ("regional", regional, mask, "plane_stress"),
             ("regional_strain", regional, mask, "plane_strain")]
    if optimized:
        cases.append(("optimized", homogeneous, optimized, "plane_stress"))
    results = {}
    for label, case, path, kinematics in cases:
        entries = {}
        for operator, solver in (("assembled", "SparseDirectUMFPACK"),
                                 ("matrix_free", "CG"), ("matrix_free_portable", "CGJacobi")):
            item = solve(exe, case, path, operator, solver, kinematics)
            entries[solver] = item
            direct = entries["SparseDirectUMFPACK"]
            for key in ("compliance", "maximum_displacement", "vertical_support_reaction",
                        "maximum_sampled_von_mises_stress"):
                if not math.isclose(item[key], direct[key], rel_tol=1e-8):
                    raise AssertionError(f"{label} {solver}: {key} disagrees with direct")
        results[label] = entries
    for solver in ("SparseDirectUMFPACK", "CGSSOR"):
        solve(exe, homogeneous, full, "matrix_free", solver, "plane_stress", invalid=True)
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--optimized-mask", type=Path, default=ROOT/
                        "benchmarks/data/l-bracket-40x40-case-run/serial-realized/solid-mask.csv")
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        results = check(args.executable, Path(directory), args.optimized_mask)
    if args.report:
        args.report.write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")
    print({k: v["CGJacobi"]["compliance"] for k, v in results.items()})

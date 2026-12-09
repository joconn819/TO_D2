#!/usr/bin/env python3
"""Compare fixed-density reference solves with optimization and iterative solves."""
import csv
import base64
import json
import math
import re
import struct
import sys
import zlib
from pathlib import Path



def load_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def density_values(prefix):
    data = Path(str(prefix) + ".vtu").read_bytes()
    match = re.search(
        rb'<DataArray[^>]*Name="density"[^>]*>(.*?)</DataArray>', data, re.S
    )
    if match is None:
        raise AssertionError(f"density array is missing from {prefix}.vtu")
    encoded = re.sub(rb"\s+", b"", match.group(1))
    header = base64.b64decode(encoded[:24])
    block_count, _, _, _ = struct.unpack("<4I", header)
    if block_count != 1:
        raise AssertionError("test density fixture unexpectedly has multiple VTK blocks")
    return zlib.decompress(base64.b64decode(encoded[24:]))


def objective_from_history(prefix, physics, allow_updates=False):
    with Path(str(prefix) + ".csv").open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    if (not rows or int(rows[0]["iteration"]) != 0 or
            (not allow_updates and len(rows) != 1)):
        raise AssertionError(f"{prefix}: expected an initial-design history row")
    key = "objective" if physics == "heat" else "compliance"
    return float(rows[0][key]), float(rows[0]["volume_fraction"])


def inspect_fixed(prefix, expected_solver, expected_operator):
    resolved = load_json(str(prefix) + ".resolved.json")
    summary = load_json(str(prefix) + ".optimization.json")
    if resolved["run_mode"] != "fixed_density_reference":
        raise AssertionError(f"{prefix}: resolved run mode is not fixed_density_reference")
    if resolved["linear_solver"] != expected_solver:
        raise AssertionError(f"{prefix}: unexpected linear solver")
    if resolved["operator_representation"] != expected_operator:
        raise AssertionError(f"{prefix}: unexpected operator representation")
    if summary["iterations"] != 0 or summary["stop_reason"] != "fixed_density_reference":
        raise AssertionError(f"{prefix}: app did not report a fixed-density solve")
    with Path(str(prefix) + ".linear-solves.csv").open(
        newline="", encoding="utf-8"
    ) as stream:
        solves = list(csv.DictReader(stream))
    if len(solves) != 1 or max(
        float(row["relative_true_residual"]) for row in solves
    ) > 1e-8:
        raise AssertionError(f"{prefix}: expected one converged state solve")
    return summary


def main():
    if len(sys.argv) != 9:
        raise SystemExit(
            "usage: check_fixed_density_reference.py PHYSICS DIRECT OPT-EVAL "
            "ITERATIVE-JACOBI ITERATIVE-MATRIX-FREE ITERATIVE-CG "
            "ITERATIVE-SSOR TOLERANCE"
        )
    (physics, direct, optimization_eval, iterative_assembled,
     iterative_matrix_free, iterative_cg, iterative_ssor, tolerance) = sys.argv[1:]
    tolerance = float(tolerance)
    direct_summary = inspect_fixed(direct, "SparseDirectUMFPACK", "assembled")
    assembled_summary = inspect_fixed(iterative_assembled, "CGJacobi", "assembled")
    matrix_free_summary = inspect_fixed(iterative_matrix_free, "CGJacobi", "matrix_free")
    cg_summary = inspect_fixed(iterative_cg, "CG", "assembled")
    ssor_summary = inspect_fixed(iterative_ssor, "CGSSOR", "assembled")
    if load_json(str(optimization_eval) + ".resolved.json")["run_mode"] != "optimization":
        raise AssertionError("reference optimization evaluation must use optimization mode")

    direct_objective, direct_volume = objective_from_history(direct, physics)
    eval_objective, eval_volume = objective_from_history(
        optimization_eval, physics, allow_updates=True
    )
    if not math.isclose(direct_objective, eval_objective, rel_tol=tolerance, abs_tol=1e-12):
        raise AssertionError("fixed-density direct solve does not match optimization evaluation")
    if not math.isclose(direct_volume, eval_volume, rel_tol=0.0, abs_tol=1e-12):
        raise AssertionError("fixed-density direct solve and optimization volumes differ")

    values = []
    for prefix, summary in ((direct, direct_summary),
                            (iterative_assembled, assembled_summary),
                            (iterative_matrix_free, matrix_free_summary),
                            (iterative_cg, cg_summary),
                            (iterative_ssor, ssor_summary)):
        objective, volume = objective_from_history(prefix, physics)
        if not math.isclose(objective, direct_objective, rel_tol=tolerance, abs_tol=1e-12):
            raise AssertionError(f"{prefix}: iterative/direct response mismatch")
        if not math.isclose(volume, direct_volume, rel_tol=0.0, abs_tol=1e-12):
            raise AssertionError(f"{prefix}: fixed-density volume mismatch")
        values.append(density_values(prefix))
    for values_other in values[1:]:
        if values_other != values[0]:
            raise AssertionError("fixed-density solver paths changed the density field")
    print(f"{physics}: direct and iterative fixed-density references agree")


if __name__ == "__main__":
    main()

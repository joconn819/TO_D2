#!/usr/bin/env python3
"""Validate the diagnostic-only warm-started CG BESO swap estimator."""

import json
import math
import sys
import csv
from pathlib import Path


def load_run(prefix):
    prefix = Path(prefix)
    optimization = json.loads(
        prefix.with_suffix(".optimization.json").read_text(encoding="utf-8")
    )
    return prefix, optimization


def check_run(prefix, optimization, reference):
    candidates = optimization.get("beso_candidate_reanalysis", [])
    if len(candidates) != 8:
        raise SystemExit(f"expected 8 candidate records at {prefix}, got {len(candidates)}")
    if not math.isclose(optimization["final_objective"], 2.854612679800027,
                        rel_tol=0.0, abs_tol=2e-10):
        raise SystemExit(f"diagnostic changed final BESO response at {prefix}")
    for candidate in candidates:
        if candidate["iteration"] != 31:
            raise SystemExit("candidate diagnostic ran at an unexpected state")
        if candidate["cgm_iterations"] != 40:
            raise SystemExit("warm-start CG diagnostic did not use 40 iterations")
        if not all(math.isfinite(candidate[key]) for key in (
            "first_order_compliance_change", "cgm_compliance_change",
            "cgm_relative_residual", "direct_compliance_change")):
            raise SystemExit("candidate diagnostic contains a non-finite metric")
        if candidate["cgm_relative_residual"] <= 0.0:
            raise SystemExit("candidate CG diagnostic unexpectedly has zero residual")
    history = prefix.with_suffix(".csv")
    stl = prefix.with_suffix(".stl")
    reference_rows = list(csv.DictReader(
        (reference / "cpu" / "run.csv").open(encoding="utf-8")
    ))
    run_rows = list(csv.DictReader(history.open(encoding="utf-8")))
    if len(reference_rows) != len(run_rows):
        raise SystemExit("candidate probe changed the optimization history length")
    for row_index, (expected, actual) in enumerate(zip(reference_rows, run_rows)):
        for key in expected:
            if key in ("iteration", "material_interpolation"):
                if expected[key] != actual[key]:
                    raise SystemExit(f"candidate probe changed {key} at row {row_index}")
            elif not math.isclose(float(expected[key]), float(actual[key]),
                                  rel_tol=1e-9, abs_tol=1e-11):
                raise SystemExit(f"candidate probe changed {key} at row {row_index}")
    if stl.read_bytes() != (reference / "cpu" / "run.stl").read_bytes():
        raise SystemExit("candidate probe changed the archived realized STL")
    return candidates


def main(cpu_prefix, cuda_prefix=None):
    repository = Path(__file__).resolve().parents[1]
    reference = repository / "docs/assets/data/beso-finite-change-swap-screen"
    cpu_prefix, cpu_data = load_run(cpu_prefix)
    cpu_candidates = check_run(cpu_prefix, cpu_data, reference)
    if cuda_prefix is None:
        return
    cuda_prefix, cuda_data = load_run(cuda_prefix)
    cuda_candidates = cuda_data.get("beso_candidate_reanalysis", [])
    if len(cuda_candidates) != len(cpu_candidates):
        raise SystemExit("CPU and CUDA diagnostic candidate counts differ")
    for cpu, cuda in zip(cpu_candidates, cuda_candidates):
        if (cpu["add_cell"], cpu["remove_cell"]) != (
                cuda["add_cell"], cuda["remove_cell"]):
            raise SystemExit("CPU and CUDA selected different candidate swaps")
        for key in ("first_order_compliance_change", "cgm_compliance_change",
                    "cgm_relative_residual", "direct_compliance_change"):
            if not math.isclose(cpu[key], cuda[key], rel_tol=1e-9, abs_tol=1e-11):
                raise SystemExit(f"CPU/CUDA {key} differs: {cpu[key]} vs {cuda[key]}")
    if cuda_prefix.with_suffix(".stl").read_bytes() != cpu_prefix.with_suffix(".stl").read_bytes():
        raise SystemExit("CPU and CUDA realized BESO STLs differ")


if __name__ == "__main__":
    if len(sys.argv) not in (2, 3):
        raise SystemExit("usage: check_beso_cgm_diagnostic.py CPU_PREFIX [CUDA_PREFIX]")
    main(sys.argv[1], sys.argv[2] if len(sys.argv) == 3 else None)

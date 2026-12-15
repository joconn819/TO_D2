#!/usr/bin/env python3
"""Validate diagnostic-only BESO candidate estimates and unchanged trajectories."""

import json
import math
import sys
import csv
import subprocess
import tempfile
from pathlib import Path


def load_run(prefix):
    prefix = Path(prefix)
    optimization = json.loads(
        prefix.with_suffix(".optimization.json").read_text(encoding="utf-8")
    )
    resolved = json.loads(
        prefix.with_suffix(".resolved.json").read_text(encoding="utf-8")
    )
    options = resolved.get("optimization", {})
    expected_state_count = options.get("beso_candidate_reanalysis_state_count", 1)
    expected_interval = options.get("beso_candidate_reanalysis_state_interval", 10)
    expected_cg_iterations = options.get("beso_candidate_reanalysis_cg_iterations", 40)
    return prefix, optimization, expected_state_count, expected_interval, expected_cg_iterations


def check_run(prefix, optimization, expected_state_count, expected_interval,
              expected_cg_iterations, reference):
    candidates = optimization.get("beso_candidate_reanalysis", [])
    states = {}
    for candidate in candidates:
        states.setdefault(candidate["iteration"], []).append(candidate)
    state_iterations = sorted(states)
    if len(state_iterations) != expected_state_count:
        raise SystemExit(
            f"expected {expected_state_count} candidate states at {prefix}, "
            f"got {state_iterations}"
        )
    if any(len(state_candidates) != 8 for state_candidates in states.values()):
        raise SystemExit("each sampled BESO state must contain eight legal swaps")
    if any(right - left != expected_interval for left, right in
           zip(state_iterations, state_iterations[1:])):
        raise SystemExit(f"candidate state spacing differs from {expected_interval}")
    control = json.loads(reference.with_suffix(".optimization.json").read_text())
    if not math.isclose(optimization["final_objective"], control["final_objective"],
                        rel_tol=1e-9, abs_tol=2e-10):
        raise SystemExit(f"diagnostic changed final BESO response at {prefix}")
    for candidate in candidates:
        if not 1 <= candidate["cgm_iterations"] <= expected_cg_iterations:
            raise SystemExit("warm-start CG diagnostic exceeded its iteration cap")
        if not all(math.isfinite(candidate[key]) for key in (
            "first_order_compliance_change", "cgm_compliance_change",
            "cgm_relative_residual", "woodbury_compliance_change",
            "woodbury_seconds", "woodbury_factorization_seconds",
            "direct_reanalysis_seconds",
            "direct_compliance_change")):
            raise SystemExit("candidate diagnostic contains a non-finite metric")
        if candidate["cgm_relative_residual"] <= 0.0:
            raise SystemExit("candidate CG diagnostic unexpectedly has zero residual")
        if abs(candidate["woodbury_compliance_change"] -
               candidate["direct_compliance_change"]) > 1e-8:
            raise SystemExit("Woodbury finite variation differs from direct reanalysis")
        if candidate["woodbury_seconds"] < 0.0 or \
                candidate["woodbury_factorization_seconds"] < 0.0 or \
                candidate["direct_reanalysis_seconds"] <= 0.0:
            raise SystemExit("candidate timing record is invalid")
    history = prefix.with_suffix(".csv")
    stl = prefix.with_suffix(".stl")
    reference_rows = list(csv.DictReader(
        reference.with_suffix(".csv").open(encoding="utf-8")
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
    if stl.read_bytes() != reference.with_suffix(".stl").read_bytes():
        raise SystemExit("candidate probe changed the control realized STL")
    return candidates


def main(cpu_prefix, executable, cuda_prefix=None):
    repository = Path(__file__).resolve().parents[1]
    case = json.loads((repository / "cases/beso-swap-reanalysis-64x32-80.json").read_text())
    case["optimization"]["beso_candidate_reanalysis_count"] = 0
    case["optimization"]["beso_candidate_reanalysis_state_count"] = 1
    with tempfile.TemporaryDirectory() as directory:
        case_path = Path(directory) / "control.json"
        case_path.write_text(json.dumps(case))
        subprocess.run([
            sys.executable, str(repository / "tools/topd2.py"), "run", str(case_path),
            "--executable", executable, "--backend", "serial", "--output-dir", directory,
        ], check=True, stdout=subprocess.DEVNULL)
        reference = Path(directory) / case["name"]
        check_backends(cpu_prefix, cuda_prefix, reference)


def check_backends(cpu_prefix, cuda_prefix, reference):
    (cpu_prefix, cpu_data, expected_states, expected_interval,
     expected_cg_iterations) = load_run(cpu_prefix)
    cpu_candidates = check_run(cpu_prefix, cpu_data, expected_states,
                               expected_interval, expected_cg_iterations, reference)
    if cuda_prefix is None:
        return
    (cuda_prefix, cuda_data, cuda_expected_states, cuda_expected_interval,
     cuda_expected_cg_iterations) = load_run(cuda_prefix)
    if (cuda_expected_states, cuda_expected_interval, cuda_expected_cg_iterations) != \
            (expected_states, expected_interval, expected_cg_iterations):
        raise SystemExit("CPU and CUDA candidate sampling contracts differ")
    cuda_candidates = cuda_data.get("beso_candidate_reanalysis", [])
    if len(cuda_candidates) != len(cpu_candidates):
        raise SystemExit("CPU and CUDA diagnostic candidate counts differ")
    for cpu, cuda in zip(cpu_candidates, cuda_candidates):
        if (cpu["add_cell"], cpu["remove_cell"]) != (
                cuda["add_cell"], cuda["remove_cell"]):
            raise SystemExit("CPU and CUDA selected different candidate swaps")
        for key in ("first_order_compliance_change", "woodbury_compliance_change",
                    "direct_compliance_change"):
            if not math.isclose(cpu[key], cuda[key], rel_tol=1e-9, abs_tol=1e-11):
                raise SystemExit(f"CPU/CUDA {key} differs: {cpu[key]} vs {cuda[key]}")
    if cuda_prefix.with_suffix(".stl").read_bytes() != cpu_prefix.with_suffix(".stl").read_bytes():
        raise SystemExit("CPU and CUDA realized BESO STLs differ")


if __name__ == "__main__":
    if len(sys.argv) not in (3, 4):
        raise SystemExit("usage: check_beso_cgm_diagnostic.py CPU_PREFIX EXECUTABLE [CUDA_PREFIX]")
    main(sys.argv[1], sys.argv[2], sys.argv[3] if len(sys.argv) == 4 else None)

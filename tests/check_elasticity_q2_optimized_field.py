#!/usr/bin/env python3
"""Check the fixed-density Q2 application result against the SciPy reference."""

import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from density_grid_3d import read_vtu_density_3d  # noqa: E402


def main() -> int:
    if len(sys.argv) != 5:
        raise SystemExit(
            "usage: check_elasticity_q2_optimized_field.py "
            "APP-OUTPUT-PREFIX DESIGN-JSON INDEPENDENT-JSON RELATIVE-TOLERANCE"
        )
    prefix, design_path = map(Path, sys.argv[1:3])
    independent_path = None if sys.argv[3] == "-" else Path(sys.argv[3])
    tolerance = float(sys.argv[4])
    if not math.isfinite(tolerance) or tolerance <= 0.0:
        raise ValueError("relative tolerance must be finite and positive")

    design = json.loads(design_path.read_text(encoding="utf-8"))["values"]
    if len(design) != 1024:
        raise AssertionError(f"expected 1,024 coarse densities, found {len(design)}")
    field = read_vtu_density_3d(Path(str(prefix) + ".vtu"))
    actual = np.asarray(field.density, dtype=np.float64).ravel(order="C")
    expected = np.asarray(design, dtype=np.float64)
    if actual.shape != expected.shape or not np.allclose(
            actual, expected, rtol=0.0, atol=6e-8):
        raise AssertionError(
            "fixed-density Q2 run changed or reordered the supplied field "
            "beyond float32 VTU export precision")

    with Path(str(prefix) + ".csv").open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 1 or int(rows[0]["iteration"]) != 0:
        raise AssertionError("fixed-density Q2 run must have exactly one initial history row")
    app_compliance = float(rows[0]["compliance"])
    with Path(str(prefix) + ".linear-solves.csv").open(
            newline="", encoding="utf-8") as stream:
        solves = list(csv.DictReader(stream))
    if len(solves) != 1 or solves[0]["solve_role"] != "state_for_compliance":
        raise AssertionError("fixed-density Q2 reference must perform one state solve")
    app_residual = float(solves[0]["relative_true_residual"])
    if not math.isfinite(app_residual) or app_residual > 1e-9:
        raise AssertionError(f"TO_D2 Q2 residual is too large: {app_residual}")
    if independent_path is None:
        print(f"Q2 application field and state solve passed (residual {app_residual:.3g})")
        return 0

    reference = json.loads(independent_path.read_text(encoding="utf-8"))
    checks = reference["equilibrium_checks"]
    if any(value != "pass" for key, value in checks.items()
           if key.endswith("_status")):
        raise AssertionError("independent Q2 residual or equilibrium check failed")
    for key in ("relative_free_residual", "relative_force_imbalance",
                "relative_moment_imbalance"):
        if not math.isfinite(float(reference[key])):
            raise AssertionError(f"independent Q2 {key} is not finite")
    if reference.get("application_comparison", {}).get("status") != "pass":
        raise AssertionError("independent reference did not pass application comparison")
    reference_compliance = float(reference["compliance"])
    relative_error = abs(app_compliance - reference_compliance) / max(
        abs(reference_compliance), np.finfo(np.float64).tiny)
    if relative_error > tolerance:
        raise AssertionError(
            f"Q2 compliance differs from independent reference by {relative_error:.6g}, "
            f"above {tolerance:.6g}")
    print(f"Q2 optimized-field response agrees (relative error {relative_error:.6g})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

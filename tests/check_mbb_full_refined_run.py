#!/usr/bin/env python3
"""Check the refined full-MBB optimization and compare Serial/CUDA runs."""

import csv
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from density_input import read_vtu_density  # noqa: E402


def read_run(prefix):
    prefix = Path(prefix)
    summary = json.loads(Path(str(prefix) + ".optimization.json").read_text())
    case = json.loads(Path(str(prefix) + ".resolved.json").read_text())
    with Path(str(prefix) + ".csv").open(newline="") as stream:
        history = list(csv.DictReader(stream))
    grid = read_vtu_density(Path(str(prefix) + ".vtu"))
    assert case["benchmark"] == "mbb_full"
    assert (case["mesh"]["nx"], case["mesh"]["ny"]) in {
        (60, 20), (120, 40)
    }
    assert len(history) >= 2
    assert summary["final_objective"] < summary["initial_objective"]
    assert math.isclose(summary["volume_fraction"], 0.5, abs_tol=1e-10)
    assert summary["stop_reason"] == "change_tolerance"
    assert float(history[-1]["max_design_change"]) <= 0.010000001
    assert (grid.nx, grid.ny) == (case["mesh"]["nx"], case["mesh"]["ny"])
    if case["realization"]["enabled"]:
        realization = json.loads(Path(str(prefix) + ".realization.json").read_text())
        solid = json.loads(Path(str(prefix) + ".reanalysis.json").read_text())
        assert realization["format"] == "TO_D2_MBB_FULL_ADAPTATION_REALIZATION_2D"
        assert realization["validation"]["watertight"]
        assert realization["validation"]["single_edge_connected_component"]
        assert realization["validation"]["lower_left_pin_retained"]
        assert realization["validation"]["lower_right_roller_retained"]
        assert realization["validation"]["upper_center_load_patch_retained"]
        assert Path(str(prefix) + ".stl").stat().st_size > 0
        assert solid["benchmark"] == "mbb_full_adaptation"
        assert solid["relative_free_residual"] < 1e-9
        assert solid["relative_vertical_force_imbalance"] < 1e-9
    return summary, history, grid


def compare(first, second):
    summary_a, history_a, grid_a = first
    summary_b, history_b, grid_b = second
    assert len(history_a) == len(history_b)
    assert math.isclose(summary_a["final_objective"],
                        summary_b["final_objective"],
                        rel_tol=1e-9, abs_tol=1e-9)
    for column, tolerance in (
        ("compliance", 5e-10),
        ("volume_fraction", 5e-10),
        # This scalar uses a backend reduction over the full density update;
        # allow a small Float64 reduction-order difference without weakening
        # objective, volume, or final-field checks.
        ("max_design_change", 2e-9),
    ):
        deltas = [abs(float(a[column]) - float(b[column]))
                  for a, b in zip(history_a, history_b)]
        assert max(deltas) <= tolerance, (column, max(deltas), tolerance)
    density_a = [v for row in grid_a.density for v in row]
    density_b = [v for row in grid_b.density for v in row]
    assert len(density_a) == len(density_b)
    assert max(abs(a - b) for a, b in zip(density_a, density_b)) <= 2e-7


def main(args):
    if len(args) not in (1, 2):
        raise SystemExit("usage: check_mbb_full_refined_run.py PREFIX [OTHER_PREFIX]")
    first = read_run(args[0])
    if len(args) == 2:
        compare(first, read_run(args[1]))


if __name__ == "__main__":
    main(sys.argv[1:])

#!/usr/bin/env python3
"""Check the imported L-shaped heat case and optional backend parity."""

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
    resolved = json.loads(Path(str(prefix) + ".resolved.json").read_text())
    roles = json.loads(Path(str(prefix) + ".domain-regions.json").read_text())
    history = list(csv.DictReader(Path(str(prefix) + ".csv").open(newline="")))
    grid = read_vtu_density(Path(str(prefix) + ".vtu"))

    assert resolved["name"] == "heat-l-shaped-32x32"
    assert resolved["mesh"]["effective_subdivisions"] == [32, 32]
    assert resolved["mesh"]["gmsh_boundary_fluxes"] == [[2, 100.0]]
    assert math.isclose(
        resolved["mesh"]["gmsh_boundary_flux_integral"], 50.0,
        rel_tol=0.0, abs_tol=1e-12,
    )
    assert resolved["load"]["heat_source"] == 0.0
    assert roles["dimensions_xy"] == [32, 32]
    assert roles["role_counts"] == {
        "design": 768, "nondesign_solid": 0, "nondesign_void": 256
    }
    assert (grid.nx, grid.ny) == (32, 32)
    assert summary["optimization_dofs"] == 833
    assert summary["iterations"] == 40
    assert summary["stop_reason"] == "iteration_limit"
    assert summary["final_objective"] < summary["initial_objective"]
    assert math.isclose(summary["volume_fraction"], 0.3, abs_tol=1e-10)
    assert len(history) == 41

    codes = [[code for code, count in row for _ in range(count)]
             for row in roles["rows_yx_run_length_encoded"]]
    design_values = []
    for y, row in enumerate(grid.density):
        for x, density in enumerate(row):
            if codes[y][x] == 2:
                assert math.isclose(density, 1e-3, abs_tol=2e-7)
            else:
                design_values.append(density)
    assert len(design_values) == 768
    assert math.isclose(sum(design_values) / len(design_values), 0.3,
                        abs_tol=2e-7)
    return summary, history, grid


def main(args):
    if len(args) not in (1, 2):
        raise SystemExit("usage: check_heat_l_shaped.py PREFIX [CUDA_PREFIX]")
    first = read_run(args[0])
    if len(args) == 2:
        second = read_run(args[1])
        summary_a, history_a, grid_a = first
        summary_b, history_b, grid_b = second
        assert len(history_a) == len(history_b)
        for column in ("objective", "volume_fraction", "max_design_change"):
            for row_a, row_b in zip(history_a, history_b):
                value_a = float(row_a[column])
                value_b = float(row_b[column])
                tolerance = max(
                    2e-9, 2e-12 * max(abs(value_a), abs(value_b)))
                delta = abs(value_a - value_b)
                assert delta <= tolerance, (column, delta, tolerance)
        values_a = [value for row in grid_a.density for value in row]
        values_b = [value for row in grid_b.density for value in row]
        assert max(abs(a - b) for a, b in zip(values_a, values_b)) <= 2e-7
        assert math.isclose(summary_a["final_objective"],
                            summary_b["final_objective"], rel_tol=1e-10,
                            abs_tol=1e-10)


if __name__ == "__main__":
    main(sys.argv[1:])

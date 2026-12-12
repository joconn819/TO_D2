#!/usr/bin/env python3
"""Check refined imported Gmsh roles and optional CPU/CUDA parity."""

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
    roles = json.loads(Path(str(prefix) + ".domain-regions.json").read_text())
    history = list(csv.DictReader(Path(str(prefix) + ".csv").open(newline="")))
    grid = read_vtu_density(Path(str(prefix) + ".vtu"))
    assert roles["dimensions_xy"] == [6, 4]
    assert roles["cell_spacing_xy"] == [0.5, 0.5]
    assert roles["role_counts"] == {
        "design": 8, "nondesign_solid": 8, "nondesign_void": 8
    }
    assert (grid.nx, grid.ny) == (6, 4)
    assert summary["iterations"] == 4
    assert summary["final_objective"] < summary["initial_objective"]
    assert math.isclose(summary["volume_fraction"], 0.5, abs_tol=1e-10)
    role_rows = roles["rows_yx_run_length_encoded"]
    codes = [[code for code, count in row for _ in range(count)]
             for row in role_rows]
    active = []
    for y, row in enumerate(grid.density):
        for x, density in enumerate(row):
            if codes[y][x] == 1:
                assert abs(density - 1.0) <= 2e-7
            elif codes[y][x] == 2:
                assert abs(density - 1e-3) <= 2e-7
            else:
                active.append(density)
    assert len(active) == 8
    assert math.isclose(sum(active) / len(active), 0.5, abs_tol=2e-7)
    return summary, history, grid


def main(args):
    if len(args) not in (1, 2):
        raise SystemExit("usage: check_heat_gmsh_refined.py PREFIX [OTHER_PREFIX]")
    first = read_run(args[0])
    if len(args) == 2:
        second = read_run(args[1])
        summary_a, history_a, grid_a = first
        summary_b, history_b, grid_b = second
        assert len(history_a) == len(history_b)
        assert math.isclose(summary_a["final_objective"],
                            summary_b["final_objective"], rel_tol=1e-10,
                            abs_tol=1e-10)
        for column in ("objective", "volume_fraction", "max_design_change"):
            delta = max(abs(float(a[column]) - float(b[column]))
                        for a, b in zip(history_a, history_b))
            assert delta <= 2e-9, (column, delta)
        values_a = [v for row in grid_a.density for v in row]
        values_b = [v for row in grid_b.density for v in row]
        assert max(abs(a - b) for a, b in zip(values_a, values_b)) <= 2e-7


if __name__ == "__main__":
    main(sys.argv[1:])

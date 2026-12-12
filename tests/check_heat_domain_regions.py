#!/usr/bin/env python3
"""Validate generated 2D heat optimization with passive domain regions."""

import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))

from density_input import read_vtu_density  # noqa: E402


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def validate(prefix):
    prefix = Path(prefix)
    resolved = json.loads(
        Path(str(prefix) + ".resolved.json").read_text(encoding="utf-8")
    )
    summary = json.loads(
        Path(str(prefix) + ".optimization.json").read_text(encoding="utf-8")
    )
    role_map = json.loads(
        Path(str(prefix) + ".domain-regions.json").read_text(encoding="utf-8")
    )
    require(len(resolved["domain_regions"]) == 2,
            "resolved case lost named domain regions")
    require(role_map["role_counts"] == {
        "design": 22, "nondesign_solid": 8, "nondesign_void": 2,
    }, "archived role map differs from the regional case")
    require(summary["iterations"] == 20,
            "regional case did not complete its configured updates")
    require(summary["final_objective"] < summary["initial_objective"],
            "regional heat objective did not improve")
    require(math.isclose(summary["volume_fraction"], 0.4,
                         rel_tol=0.0, abs_tol=1e-8),
            "reported volume fraction is not design-domain volume")

    grid = read_vtu_density(Path(str(prefix) + ".vtu"))
    require((grid.nx, grid.ny) == (8, 4), "regional density mesh changed")
    active = []
    for y, row in enumerate(grid.density):
        for x, density in enumerate(row):
            if x >= 6:
                require(abs(density - 1.0) <= 2e-7,
                        "nondesign-solid attachment density changed")
            elif x in (2, 3) and y == 0:
                require(abs(density - 1e-3) <= 2e-7,
                        "nondesign-void keep-out density changed")
            else:
                active.append(density)
    require(len(active) == 22, "active design-cell count is incorrect")
    require(math.isclose(sum(active) / len(active), 0.4,
                         rel_tol=0.0, abs_tol=2e-7),
            "design-only material volume differs from target")
    print(f"validated passive regions and design-only volume for {prefix.name}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: check_heat_domain_regions.py CASE_PREFIX")
    validate(sys.argv[1])

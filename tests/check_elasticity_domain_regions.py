#!/usr/bin/env python3
"""Validate 2D elasticity optimization with passive domain regions."""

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
        "design": 26, "nondesign_solid": 4, "nondesign_void": 2,
    }, "archived role map differs from the elasticity regional case")
    require(summary["iterations"] == 2,
            "regional elasticity case did not complete its configured updates")
    require(math.isfinite(summary["final_objective"]),
            "regional elasticity objective is not finite")
    require(math.isclose(summary["volume_fraction"], 0.4,
                         rel_tol=0.0, abs_tol=1e-8),
            "reported volume fraction is not design-domain volume")
    volumes = json.loads(Path(str(prefix) + ".volumes.json").read_text(encoding="utf-8"))
    for key, expected in {"design_domain": 1.625, "design_material": 0.65,
                          "fixed_solid": 0.25, "keepout": 0.125,
                          "total_domain": 2.0, "total_material": 0.9}.items():
        require(math.isclose(volumes[key], expected, rel_tol=0.0, abs_tol=1e-8),
                f"incorrect regional volume {key}")

    grid = read_vtu_density(Path(str(prefix) + ".vtu"))
    require((grid.nx, grid.ny) == (8, 4), "regional density mesh changed")
    active = []
    for y, row in enumerate(grid.density):
        for x, density in enumerate(row):
            if x in (2, 3) and y in (1, 2):
                require(abs(density - 1.0) <= 2e-7,
                        "nondesign-solid region density changed")
            elif x in (4, 5) and y == 1:
                require(abs(density - 1e-3) <= 2e-7,
                        "nondesign-void region density changed")
            else:
                active.append(density)
    require(len(active) == 26, "active design-cell count is incorrect")
    require(math.isclose(sum(active) / len(active), 0.4,
                         rel_tol=0.0, abs_tol=2e-7),
            "design-only material volume differs from target")
    print(f"validated passive elasticity regions for {prefix.name}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: check_elasticity_domain_regions.py CASE_PREFIX")
    validate(sys.argv[1])

#!/usr/bin/env python3
"""Analytic and heterogeneous conservation checks for heat flux recovery."""

import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "benchmarks"))
from recover_heat_flux import recover


def main():
    case = json.loads((ROOT / "cases/heat-two-hotspots-2d-reference.json").read_text())
    case["load"]["source_regions"] = []
    case["load"]["sink"]["width_y"] = 1.0
    nx, ny = 12, 8
    case["mesh"].update(nx=nx, ny=ny)
    result, xflux, yflux = recover(case, np.ones((ny, nx)), include_faces=True)
    expected = np.broadcast_to((np.arange(nx + 1) / nx - 1) / ny, xflux.shape)
    assert np.max(np.abs(xflux - expected)) < 1e-12
    assert np.max(np.abs(yflux)) < 1e-12
    assert result["relative_global_imbalance"] < 1e-12
    case["load"]["source_regions"] = json.loads(
        (ROOT / "cases/heat-two-hotspots-2d-reference.json").read_text()
    )["load"]["source_regions"]
    case["load"]["sink"]["width_y"] = 0.25
    density = np.linspace(0.2, 0.9, nx * ny).reshape(ny, nx)
    result = recover(case, density)
    assert result["max_recovered_cell_imbalance"] < 1e-12
    assert result["relative_global_imbalance"] < 1e-12
    assert abs(result["recovered_sink_rate"] - result["weak_reaction"]) < 1e-12
    print("Heat flux recovery checks passed")


if __name__ == "__main__":
    main()

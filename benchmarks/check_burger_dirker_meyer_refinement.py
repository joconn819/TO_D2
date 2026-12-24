#!/usr/bin/env python3
"""Check the bounded 40³ native run and compare it with the 20³ field."""

import json
import csv
from pathlib import Path

import numpy as np

from heat_volume_to_sink_3d_reference import _density, solve

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / "docs/assets/data/burger-dirker-meyer-native-20261224"


def main():
    densities = {}
    records = {}
    for n in (20, 40):
        name = f"heat-burger-dirker-meyer-{n}"
        case = json.loads((ROOT / "cases" / (name + ".json")).read_text())
        prefix = ARCHIVE / "cuda" / name
        density, digest = _density(case, prefix.with_suffix(".vtu"))
        densities[n] = density
        native = json.loads(prefix.with_suffix(".optimization.json").read_text())
        if n == 40:
            reference_case = dict(case, optimization=dict(case["optimization"], penalty=3.),
                constraints=[{"type": "mean_temperature", "upper_bound": 0., "scale": 1.,
                              "region": case["response"]["region"]}])
            result = solve(reference_case, density, cell_sources=1-density**3,
                           linear_solver="cg_jacobi")
            gap = abs(result["mean_temperature"] - native["final_objective"])
            assert gap < 3e-6, gap
            assert result["relative_free_residual"] < 1e-9
            assert result["relative_heat_imbalance"] < 1e-9
            records["independent_q1"] = dict(mean=result["mean_temperature"],
                native_absolute_gap=gap, relative_free_residual=result["relative_free_residual"],
                relative_heat_imbalance=result["relative_heat_imbalance"],
                generated_heat=result["total_heat_input"])
        assert abs(float(density.mean()) - .1) < 2e-5
        assert native["iterations"] == 60
        records[str(n)] = dict(mean=native["final_objective"], density_sha256=digest,
                               mean_density=float(density.mean()))
    restricted = densities[40].reshape(20, 2, 20, 2, 20, 2).mean(axis=(1, 3, 5))
    records["refinement"] = dict(
        relative_mean_change=(records["40"]["mean"]-records["20"]["mean"])/records["20"]["mean"],
        mean_absolute_density_difference=float(np.mean(abs(restricted-densities[20]))))
    serial_prefix = ARCHIVE / "serial" / "heat-burger-dirker-meyer-40"
    cuda_prefix = ARCHIVE / "cuda" / "heat-burger-dirker-meyer-40"
    serial_density, digest = _density(case, serial_prefix.with_suffix(".vtu"))
    with serial_prefix.with_suffix(".csv").open() as stream:
        serial_history = list(csv.DictReader(stream))
    with cuda_prefix.with_suffix(".csv").open() as stream:
        cuda_history = list(csv.DictReader(stream))
    assert len(serial_history) == len(cuda_history) == 61
    history_gap = max(abs(float(a["objective"])-float(b["objective"]))
                      for a, b in zip(serial_history, cuda_history))
    assert history_gap < 1e-6, history_gap
    records["backend_comparison"] = dict(serial_density_sha256=digest,
        max_density_gap=float(np.max(abs(serial_density-densities[40]))),
        rms_density_gap=float(np.sqrt(np.mean((serial_density-densities[40])**2))),
        max_objective_history_gap=history_gap)
    (ARCHIVE / "refinement-check.json").write_text(json.dumps(records, indent=2) + "\n")
    print("Native heat refinement check passed")


if __name__ == "__main__":
    main()

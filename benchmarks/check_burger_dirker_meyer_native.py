#!/usr/bin/env python3
"""Verify native Burger–Dirker–Meyer runs using an independent Q1 solve."""

import csv
import json
from pathlib import Path

import numpy as np

from heat_volume_to_sink_3d_reference import _density, solve

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / "docs/assets/data/burger-dirker-meyer-native-20261224"
NAME = "heat-burger-dirker-meyer-20"


def main():
    case = json.loads((ROOT / "cases" / (NAME + ".json")).read_text())
    # The reference evaluates a mean response through its constraint interface.
    reference_case = dict(case, constraints=[{
        "type": "mean_temperature", "upper_bound": 0., "scale": 1.,
        "region": case["response"]["region"]}])
    records, fields, histories = {}, {}, {}
    for backend in ("serial", "cuda"):
        prefix = ARCHIVE / backend / NAME
        density, digest = _density(case, prefix.with_suffix(".vtu"))
        fields[backend] = density
        native = json.loads(prefix.with_suffix(".optimization.json").read_text())
        with prefix.with_suffix(".csv").open() as stream:
            history = list(csv.DictReader(stream))
        histories[backend] = history
        checks = {}
        for phase, rho, penalty in (("initial", np.full_like(density, .1), 1.),
                                    ("final", density, 3.)):
            settings = dict(reference_case, optimization=dict(case["optimization"], penalty=penalty))
            result = solve(settings, rho, cell_sources=1 - rho**penalty)
            gap = abs(result["mean_temperature"] - native[phase + "_objective"])
            assert gap < 3e-6, (backend, phase, gap)
            assert result["relative_free_residual"] < 1e-9
            assert result["relative_heat_imbalance"] < 1e-9
            checks[phase] = dict(mean=result["mean_temperature"], native_absolute_gap=gap,
                                 generated_heat=result["total_heat_input"],
                                 relative_heat_imbalance=result["relative_heat_imbalance"],
                                 relative_free_residual=result["relative_free_residual"])
        assert abs(float(density.mean()) - .1) < 2e-5
        assert len(history) == 61
        records[backend] = dict(checks=checks, mean_density=float(density.mean()),
                                density_sha256=digest, stop_reason=native["stop_reason"])
    density_gap = float(np.max(abs(fields["serial"] - fields["cuda"])))
    density_rms = float(np.sqrt(np.mean((fields["serial"] - fields["cuda"])**2)))
    history_gap = max(abs(float(a["objective"]) - float(b["objective"]))
                      for a, b in zip(histories["serial"], histories["cuda"]))
    assert density_gap < 2e-4 and density_rms < 1e-5, (density_gap, density_rms)
    assert history_gap < 1e-8, history_gap
    records.update(serial_cuda_max_density_gap=density_gap,
                   serial_cuda_rms_density_gap=density_rms,
                   serial_cuda_max_objective_history_gap=history_gap)
    (ARCHIVE / "independent-check.json").write_text(json.dumps(records, indent=2) + "\n")
    print("Native design-dependent heat checks passed")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Independently reanalyse the staged 3D mean-temperature case."""

import csv
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "benchmarks"))
import heat_volume_to_sink_3d_reference as reference


def main():
    archive = ROOT / "docs/assets/data/heat-mean-active-3d-20261224"
    records = {}
    fields = {}
    for label, name in (
        ("baseline", "heat-mean-active-3d-baseline"),
        ("intermediate", "heat-mean-active-3d-intermediate"),
        ("serial", "heat-mean-active-3d"),
        ("cuda", "heat-mean-active-3d"),
    ):
        case = json.loads((ROOT / "cases" / (name + ".json")).read_text())
        prefix = archive / label / name
        density, _ = reference._density(case, prefix.with_suffix(".vtu"))
        fields[label] = density
        result = reference.solve(case, density)
        native = json.loads(prefix.with_suffix(".optimization.json").read_text())
        compliance_gap = abs(result["thermal_compliance"] - native["final_objective"])
        response_gap = abs(result["normalized_response_residual"] -
                           native["response_constraint_residuals"][0]["final"])
        assert compliance_gap < 2e-5, (label, compliance_gap)
        assert response_gap < 2e-6, (label, response_gap)
        assert result["relative_free_residual"] < 1e-9
        assert result["relative_heat_imbalance"] < 1e-9
        if label in ("serial", "cuda"):
            assert abs(result["normalized_response_residual"]) < 5e-6
            assert native["original_problem_kkt_estimate"]["inequality_multipliers"][1] > 0.1
        records[label] = {
            "mean_temperature": result["mean_temperature"],
            "normalized_response_residual": result["normalized_response_residual"],
            "reference_compliance": result["thermal_compliance"],
            "compliance_absolute_gap": compliance_gap,
            "response_residual_absolute_gap": response_gap,
            "relative_free_residual": result["relative_free_residual"],
            "relative_heat_imbalance": result["relative_heat_imbalance"],
            "native_kkt": native["original_problem_kkt_estimate"],
        }
    density_gap = float(np.max(np.abs(fields["serial"] - fields["cuda"])))
    assert density_gap < 1e-6
    histories = []
    for label in ("serial", "cuda"):
        with (archive / label / "heat-mean-active-3d.csv").open() as stream:
            histories.append(list(csv.DictReader(stream)))
    assert len(histories[0]) == len(histories[1])
    history_gap = max(abs(float(a["objective"]) - float(b["objective"]))
                      for a, b in zip(*histories))
    assert history_gap < 1e-6
    records["serial_cuda_max_density_gap"] = density_gap
    records["serial_cuda_max_objective_history_gap"] = history_gap
    (archive / "independent-check.json").write_text(json.dumps(records, indent=2) + "\n")
    print("Independent 3D mean-temperature checks passed")


if __name__ == "__main__":
    main()

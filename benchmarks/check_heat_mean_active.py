#!/usr/bin/env python3
"""Check archived active mean-temperature fields against independent Q1 solves."""

import importlib.util
import csv
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
sys.path.insert(0, str(ROOT / "benchmarks"))
from displacement_constraint_reference import _read_density_vtu

spec = importlib.util.spec_from_file_location(
    "heat_reference", ROOT / "benchmarks/heat-two-hotspot-reference.py")
reference = importlib.util.module_from_spec(spec)
spec.loader.exec_module(reference)


def main():
    archive = ROOT / "docs/assets/data/heat-mean-active-20261224"
    records = {}
    fields = {}
    for label, name, case_name in (
        ("baseline", "heat-mean-active-baseline", "heat-mean-active-baseline"),
        ("serial", "heat-mean-active-2d", "heat-mean-active-2d"),
        ("cuda", "heat-mean-active-2d", "heat-mean-active-2d"),
    ):
        case = json.loads((ROOT / "cases" / (case_name + ".json")).read_text())
        prefix = archive / label / name
        density = _read_density_vtu(prefix.with_suffix(".vtu"), 32, 16)
        fields[label] = density
        result = reference.solve(case, density, sparse=True)
        native = json.loads(prefix.with_suffix(".optimization.json").read_text())
        compliance_gap = abs(result["thermal_compliance"] - native["final_objective"])
        residual = result["mean_temperature_constraints"][0]["normalized_residual"]
        native_residual = native["response_constraint_residuals"][0]["final"]
        response_gap = abs(residual - native_residual)
        # VTU exports Float32 physical density, so allow for quantization.
        assert compliance_gap < 2e-5, (label, compliance_gap)
        assert response_gap < 2e-6, (label, response_gap)
        assert result["relative_free_residual"] < 1e-9
        assert result["relative_heat_imbalance"] < 1e-9
        if label != "baseline":
            kkt = native["original_problem_kkt_estimate"]
            assert abs(residual) < 2e-6
            assert kkt["inequality_multipliers"][1] > 0.1
            assert kkt["normalized_projected_stationarity"] < 1e-4
        records[label] = {
            "reference": result["mean_temperature_constraints"][0],
            "reference_compliance": result["thermal_compliance"],
            "compliance_absolute_gap": compliance_gap,
            "response_residual_absolute_gap": response_gap,
            "relative_free_residual": result["relative_free_residual"],
            "relative_heat_imbalance": result["relative_heat_imbalance"],
            "native_kkt": native["original_problem_kkt_estimate"],
        }
    density_gap = float(np.max(np.abs(fields["serial"] - fields["cuda"])))
    assert density_gap < 1e-6, density_gap
    records["serial_cuda_max_density_gap"] = density_gap
    histories = []
    for label in ("serial", "cuda"):
        with (archive / label / "heat-mean-active-2d.csv").open() as stream:
            histories.append(list(csv.DictReader(stream)))
    assert len(histories[0]) == len(histories[1])
    history_gap = max(abs(float(a["objective"]) - float(b["objective"]))
                      for a, b in zip(*histories))
    assert history_gap < 1e-6, history_gap
    records["serial_cuda_max_objective_history_gap"] = history_gap
    (archive / "independent-check.json").write_text(json.dumps(records, indent=2) + "\n")
    print(json.dumps({key: records[key]["response_residual_absolute_gap"]
                      for key in ("baseline", "serial", "cuda")}))


if __name__ == "__main__":
    main()

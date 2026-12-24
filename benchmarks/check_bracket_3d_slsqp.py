#!/usr/bin/env python3
"""Check a 3D SLSQP design against native fixed-design responses."""
import argparse
import csv
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from audit_bracket_2d_stationarity import evaluate as stationarity
from compare_l_bracket_stress_3d import read_density
from l_bracket_stress_optimization import density_filter
from l_bracket_stress_reference import LBracket


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    model = LBracket(20, 2)
    _, h = density_filter(model, 20, 2)
    with (args.directory / "repaired/design.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    if [int(r["active_design_index"]) for r in rows] != list(range(len(model.origins))):
        raise ValueError("invalid raw design ordering")
    raw = np.array([float(r["design_value"]) for r in rows])
    initial, _, _ = model.evaluate(h @ np.full(len(raw), .4), measure="maximum_principal")
    diagnostic, _ = stationarity(raw, model, h, initial["compliance"], 148., 147.43696540517863)
    if diagnostic["conservative_ks"] > 148. or diagnostic["volume_fraction"] > .4 + 1e-9:
        raise ValueError("repaired design is infeasible")
    result = {"reference": diagnostic, "native_evaluation_bound": 148.}
    for backend in ("serial", "cuda"):
        prefix = args.directory / "native-check" / backend
        with Path(str(prefix)+"-history.csv").open() as stream:
            history = list(csv.DictReader(stream))
        if len(history) != 1 or history[0]["iteration"] != "0":
            raise ValueError("expected zero-update native evaluation")
        field = read_density(Path(str(prefix)+"-density.csv"), 20, 2)
        density = np.array([field[tuple(origin)] for origin in model.origins])
        errors = dict(density_maximum=float(abs(density-h@raw).max()),
                      compliance_relative=abs(float(history[0]["compliance"]) /
                                              diagnostic["compliance"]-1),
                      ks_absolute=abs(float(history[0]["ks_maximum_principal_stress"]) -
                                      diagnostic["conservative_ks"]))
        if max(errors.values()) > 1e-6:
            raise ValueError(f"{backend} mismatch {errors}")
        result[backend] = errors
    (args.directory / "audit.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

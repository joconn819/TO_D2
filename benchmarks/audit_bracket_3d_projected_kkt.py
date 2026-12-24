#!/usr/bin/env python3
"""Compare native bracket stopping diagnostics with independent projected KKT."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from audit_bracket_2d_stationarity import evaluate
from l_bracket_stress_optimization import density_filter
from l_bracket_stress_reference import LBracket

ROOT = Path(__file__).resolve().parents[1]


def read_raw(path, model):
    with path.open() as stream:
        rows = list(csv.DictReader(stream))
    by_origin = {(int(float(r["x"])*20), int(float(r["y"])*20),
                  int(float(r["z"])*10)): float(r["design"]) for r in rows}
    return np.array([by_origin[tuple(origin)] for origin in model.origins])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--stopped", action="store_true")
    parser.add_argument("--strict", action="store_true")
    args = parser.parse_args()
    model = LBracket(20, 2)
    _, h = density_filter(model, 20, 2)
    report = {}
    for mode, bound, scale in (("maximum", 148., 147.43696540517863),
                               ("minimum", -125.5, 125.09492322994625)):
        if args.strict and mode != "minimum":
            continue
        suffix = "projected-kkt-strict" if args.strict else ("projected-kkt" if args.stopped else "kkt-20")
        stem = f"l-bracket-3d-{mode}-principal-{suffix}"
        report[mode] = {}
        for backend in ("serial", "cuda"):
            directory = args.directory / (f"{mode}-{backend}-strict" if args.strict else
                (f"{mode}-{backend}-stop" if args.stopped else f"{mode}-{backend}"))
            raw = read_raw(directory / (stem+".density.csv"), model)
            native = json.loads((directory / (stem+".optimization.json")).read_text())
            independent, _ = evaluate(raw, model, h, native["initial_compliance"], bound,
                                      scale, mode+"_principal")
            if abs(independent["compliance"]/native["final_compliance"]-1) > 1e-7:
                raise ValueError("independent compliance mismatch")
            if abs(independent["projected_stationarity_inf"] - native["kkt_unit_step_stationarity"]) > 1e-7:
                raise ValueError("projected stationarity mismatch")
            if abs(independent["complementarity_inf"] - native["kkt_unit_step_complementarity"]) > 1e-7:
                raise ValueError("projected complementarity mismatch")
            if args.strict and (native["projected_kkt_converged"] or
                    native["stop_reason"] != "iteration_limit" or native["iterations"] != 20):
                raise ValueError("inconsistent strict iteration cap")
            if args.stopped and (not native["projected_kkt_converged"] or
                    native["stop_reason"] != "projected_stationarity_tolerance" or
                    max(native["kkt_unit_step_stationarity"],
                        native["kkt_unit_step_complementarity"]) > .01 or
                    native["kkt_primal_infeasibility"] > 1e-6):
                raise ValueError("inconsistent projected stop")
            report[mode][backend] = dict(
                stop_reason=native["stop_reason"],
                native_normalized_stationarity=native["kkt_normalized_stationarity"],
                native_unit_step_stationarity=native["kkt_unit_step_stationarity"],
                native_unit_step_complementarity=native["kkt_unit_step_complementarity"],
                independent_projected_stationarity=independent["projected_stationarity_inf"],
                independent_complementarity=independent["complementarity_inf"],
                independent_constraints=independent["scaled_constraints"],
                independent_multipliers=independent["multipliers"],
                fit_success=independent["multiplier_fit_success"],
                compliance=independent["compliance"])
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Audit native 2D bracket KKT stopping and independent responses."""
import argparse
import json
from pathlib import Path

from audit_bracket_principal_2d_40 import audit
from audit_bracket_2d_stationarity import evaluate as stationarity
from l_bracket_stress_optimization import density_filter
from l_bracket_stress_reference import LBracket
import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    model = LBracket(20)
    _, h = density_filter(model, 20, 0)
    initial, _, _ = model.evaluate(h @ np.full(len(model.origins), .4), measure="maximum_principal")
    result = {}
    for mode in ("maximum", "minimum"):
        sign, bound = (1, 31.10341468019609) if mode == "maximum" else (-1, -23.4)
        name = f"l-bracket-2d-{mode}-principal-kkt-100"
        case = json.loads((ROOT / "cases" / (name+".json")).read_text())
        tolerance = case["optimization"]["stationarity_tolerance"]
        diagnostics, fields = {}, []
        for backend in ("serial", "cuda"):
            directory = args.directory / f"{mode}-{backend}"
            history, field, reference = audit(directory, mode, model, True, 100, case_name=name)
            native = json.loads((directory / (name+".optimization.json")).read_text())
            if native["kkt_converged"]:
                if (native["stop_reason"] != "stationarity_tolerance" or
                    max(native["kkt_normalized_stationarity"],
                        native["kkt_normalized_complementarity"],
                        native["kkt_primal_infeasibility"]) > tolerance):
                    raise ValueError("inconsistent KKT stop")
            elif native["stop_reason"] == "stationarity_tolerance":
                raise ValueError("missing KKT convergence")
            raw = np.array(json.loads((directory / "raw.json").read_text())["values"])
            independent, _ = stationarity(raw, model, h, initial["compliance"], bound, 25.,
                                          mode+"_principal")
            diagnostics[backend] = dict(updates=len(history)-1, stop_reason=native["stop_reason"],
                converged=native["kkt_converged"], stationarity=native["kkt_normalized_stationarity"],
                complementarity=native["kkt_normalized_complementarity"],
                primal=native["kkt_primal_infeasibility"], reference=reference,
                independent_stationarity=independent)
            fields.append(field)
        result[mode] = dict(diagnostics=diagnostics,
                            density_gap=max(abs(fields[0][k]-fields[1][k]) for k in fields[0]))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

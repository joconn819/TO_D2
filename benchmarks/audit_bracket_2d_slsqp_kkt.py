#!/usr/bin/env python3
"""Audit the bounded native continuation of the independent 2D reference."""
import argparse
import json
from pathlib import Path

import numpy as np

from audit_bracket_principal_2d_40 import audit
from audit_bracket_2d_stationarity import evaluate
from l_bracket_stress_optimization import density_filter
from l_bracket_stress_reference import LBracket

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    name = "l-bracket-2d-maximum-principal-slsqp-kkt-20"
    case = json.loads((ROOT / "cases" / (name + ".json")).read_text())
    opt = case["optimization"]
    bound = case["constraints"][0]["upper_bound"]
    model = LBracket(20)
    _, h = density_filter(model, 20, 0)
    initial, _, _ = model.evaluate(h @ np.full(len(model.origins), .4), measure="maximum_principal")
    start = np.array(json.loads((ROOT / "cases" / opt["initial_design_file"]).read_text())["values"])
    before, _ = evaluate(start, model, h, initial["compliance"], bound, 25., "maximum_principal")
    diagnostics, fields = {}, []
    for backend in ("serial", "cuda"):
        directory = args.directory / backend
        history, field, reference = audit(directory, "maximum", model, True, 20,
                                          allow_early=True, case_name=name)
        native = json.loads((directory / (name + ".optimization.json")).read_text())
        if native["kkt_converged"]:
            if (native["stop_reason"] != "stationarity_tolerance" or
                max(native["kkt_normalized_stationarity"], native["kkt_normalized_complementarity"],
                    native["kkt_primal_infeasibility"]) > opt["stationarity_tolerance"]):
                raise ValueError("inconsistent KKT stop")
        elif native["stop_reason"] == "stationarity_tolerance":
            raise ValueError("missing KKT convergence")
        raw = np.array(json.loads((directory / "raw.json").read_text())["values"])
        after, _ = evaluate(raw, model, h, initial["compliance"], bound, 25., "maximum_principal")
        diagnostics[backend] = dict(updates=len(history)-1, stop_reason=native["stop_reason"],
            converged=native["kkt_converged"], stationarity=native["kkt_normalized_stationarity"],
            complementarity=native["kkt_normalized_complementarity"],
            primal=native["kkt_primal_infeasibility"], reference=reference,
            independent_stationarity=after)
        fields.append(field)
    print(json.dumps(dict(initial_independent_stationarity=before, diagnostics=diagnostics,
                          density_gap=max(abs(fields[0][k]-fields[1][k]) for k in fields[0])), indent=2))


if __name__ == "__main__":
    main()

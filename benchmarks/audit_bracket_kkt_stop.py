#!/usr/bin/env python3
"""Audit native 3D bracket KKT stopping and fixed-design responses."""
import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from audit_bracket_principal_40 import audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    result = {}
    for mode in ("maximum", "minimum"):
        case = ROOT / f"cases/l-bracket-3d-{mode}-principal-kkt-20.json"
        tolerance = json.loads(case.read_text())["optimization"]["stationarity_tolerance"]
        fields, diagnostics = [], {}
        for backend in ("serial", "cuda"):
            directory = args.directory / f"{mode}-{backend}"
            history, field, reference = audit(directory, mode, case)
            native = json.loads((directory / (case.stem + ".optimization.json")).read_text())
            if native["kkt_converged"]:
                if (native["stop_reason"] != "stationarity_tolerance" or
                    max(native["kkt_normalized_stationarity"],
                        native["kkt_normalized_complementarity"],
                        native["kkt_primal_infeasibility"]) > tolerance):
                    raise ValueError("inconsistent KKT stop")
            elif native["stop_reason"] == "stationarity_tolerance":
                raise ValueError("missing KKT convergence")
            fields.append(field)
            diagnostics[backend] = dict(updates=len(history)-1, stop_reason=native["stop_reason"],
                converged=native["kkt_converged"], stationarity=native["kkt_normalized_stationarity"],
                complementarity=native["kkt_normalized_complementarity"],
                primal=native["kkt_primal_infeasibility"], reference=reference)
        gap = max(abs(fields[0][k]-fields[1][k]) for k in fields[0])
        result[mode] = dict(diagnostics=diagnostics, density_gap=gap)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

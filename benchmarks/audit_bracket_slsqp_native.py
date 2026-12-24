#!/usr/bin/env python3
"""Audit native 3D bracket runs initialized from the SLSQP references."""
import argparse
import csv
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from audit_bracket_principal_40 import audit
from audit_bracket_2d_stationarity import evaluate as stationarity
from l_bracket_stress_optimization import density_filter
from l_bracket_stress_reference import LBracket
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    result = {}
    model = LBracket(20, 2)
    _, h = density_filter(model, 20, 2)
    initial, _, _ = model.evaluate(h @ np.full(len(model.origins), .4), measure="maximum_principal")
    for mode in ("maximum", "minimum"):
        case = ROOT / f"cases/l-bracket-3d-{mode}-principal-slsqp-10.json"
        a, fa, ra = audit(args.directory / f"{mode}-serial", mode, case)
        b, fb, rb = audit(args.directory / f"{mode}-cuda", mode, case)
        if len(a) != 11 or len(b) != 11:
            raise ValueError("expected ten updates")
        gap = max(abs(fa[k]-fb[k]) for k in fa)
        history_gap = max(abs(float(x["compliance"])-float(y["compliance"])) /
                          max(1., abs(float(x["compliance"]))) for x, y in zip(a, b))
        sign, bound, scale = ((1, 148., 147.43696540517863) if mode == "maximum"
                              else (-1, -125.5, 125.09492322994625))
        diagnostics = {}
        for backend in ("serial", "cuda"):
            path = args.directory / f"{mode}-{backend}" / (case.stem + ".density.csv")
            with path.open() as stream:
                rows = list(csv.DictReader(stream))
            by_origin = {(int(float(r["x"])*20), int(float(r["y"])*20),
                          int(float(r["z"])*10)): float(r["design"]) for r in rows}
            raw = np.array([by_origin[tuple(origin)] for origin in model.origins])
            diagnostics[backend], _ = stationarity(raw, model, h, initial["compliance"],
                                                    bound, scale, mode+"_principal")
        result[mode] = dict(serial=ra, cuda=rb, density_gap=gap,
                            stationarity=diagnostics,
                            compliance_history_relative_gap=history_gap,
                            parity=gap <= 1e-6 and history_gap <= 1e-6)
    print(json.dumps(result, indent=2))
    if not all(r["parity"] for r in result.values()):
        raise SystemExit("native trajectory parity failed")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Audit native tight-bound runs after a uniform-origin bracket study."""
import argparse
import json
from pathlib import Path

from audit_bracket_2d_stationarity import evaluate
from audit_bracket_3d_projected_kkt import read_raw
from l_bracket_stress_optimization import density_filter
from l_bracket_stress_reference import LBracket


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    model = LBracket(20, 2)
    _, h = density_filter(model, 20, 2)
    results = {}
    for mode, bound, scale in (("maximum", 148., 147.43696540517863),
                               ("minimum", -125.5, 125.09492322994625)):
        results[mode] = {}
        stem = f"l-bracket-3d-{mode}-principal-uniform-repaired-kkt"
        for backend in ("serial", "cuda"):
            directory = args.directory / f"{mode}-{backend}"
            native = json.loads((directory / (stem + ".optimization.json")).read_text())
            raw = read_raw(directory / (stem + ".density.csv"), model)
            independent, _ = evaluate(raw, model, h, native["initial_compliance"],
                                      bound, scale, mode + "_principal")
            if (abs(independent["compliance"] / native["final_compliance"] - 1) > 1e-7 or
                    abs(independent["projected_stationarity_inf"] -
                        native["kkt_unit_step_stationarity"]) > 1e-7 or
                    abs(independent["complementarity_inf"] -
                        native["kkt_unit_step_complementarity"]) > 1e-7 or
                    max(independent["scaled_constraints"]) > 1e-6):
                raise ValueError(f"{mode} {backend} independent audit failed")
            results[mode][backend] = dict(native_stop=native["stop_reason"],
                iterations=native["iterations"], compliance=independent["compliance"],
                constraints=independent["scaled_constraints"],
                stationarity=independent["projected_stationarity_inf"],
                complementarity=independent["complementarity_inf"])
    args.output.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()

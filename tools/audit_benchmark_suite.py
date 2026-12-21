#!/usr/bin/env python3
"""Audit volume, objective and residual evidence from a suite run."""
import argparse
import csv
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def finite(value):
    value = float(value)
    if not math.isfinite(value):
        raise ValueError("nonfinite result")
    return value


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("suite", type=Path)
    p.add_argument("--hotspots", type=Path, help="replacement optimized hotspot run directory")
    p.add_argument("--output", type=Path)
    args = p.parse_args()
    cases = json.loads((ROOT/"benchmarks/suite-manifest.json").read_text())["cases"]
    result = {}
    for case in cases:
        folder = args.suite/case["id"]
        if case["id"] == "heat-2d-hotspots" and args.hotspots:
            folder = args.hotspots
        paths = list(folder.glob("*.optimization.json"))
        if len(paths) != 1:
            raise ValueError(f"{case['id']}: expected one optimization result in {folder}, found {len(paths)}")
        path = paths[0]
        summary = json.loads(path.read_text())
        config = json.loads((ROOT/case["case"]).read_text())
        target = config["optimization"]["volume_fraction"]
        volume = finite(summary.get("volume_fraction", summary.get("final_active_volume_fraction")))
        final = finite(summary.get("final_objective", summary.get("final_compliance")))
        initial = summary.get("initial_objective", summary.get("initial_compliance"))
        if volume > target + 1e-3 or (initial is not None and final > finite(initial)*(1+1e-8)):
            raise ValueError(f"{case['id']}: volume or objective gate failed")
        residuals = []
        for trace in folder.glob("*.linear-solves.csv"):
            with trace.open() as stream:
                residuals.extend(finite(row["relative_true_residual"]) for row in csv.DictReader(stream))
        for key in ("relative_solve_residual", "free_residual"):
            if key in summary:
                residuals.append(finite(summary[key]))
        if not residuals or max(residuals) > 1.1e-8:
            raise ValueError(f"{case['id']}: missing or excessive residual")
        response_residuals = []
        expected = config.get("constraints", [])
        recorded = summary.get("response_constraints", []) + summary.get("response_constraint_residuals", [])
        if len(recorded) + int("final_ks_von_mises_stress" in summary) != len(expected):
            raise ValueError(f"{case['id']}: missing or unexpected response constraints")
        for constraint in summary.get("response_constraints", []):
            response_residuals.append(finite(constraint["normalized_final_residual"]))
        for constraint in summary.get("response_constraint_residuals", []):
            response_residuals.append(finite(constraint["final"]))
        if "final_ks_von_mises_stress" in summary:
            constraints = config.get("constraints", [])
            stress = next(c for c in constraints if c["type"] == "ks_maximum_von_mises_stress")
            response_residuals.append((finite(summary["final_ks_von_mises_stress"]) -
                finite(stress["upper_bound"])) / finite(stress["scale"]))
        if any(r > 1e-6 for r in response_residuals):
            raise ValueError(f"{case['id']}: response constraint violated: {response_residuals}")
        result[case["id"]] = dict(initial=initial, final=final, volume=volume,
                                   final_response_residuals=response_residuals,
                                   target_volume=target, maximum_residual=max(residuals),
                                   stop=summary["stop_reason"], iterations=summary["iterations"])
        if "final_ks_von_mises_stress" in summary:
            result[case["id"]]["final_ks_von_mises_stress"] = finite(summary["final_ks_von_mises_stress"])
    content = json.dumps(result, indent=2)+"\n"
    if args.output:
        args.output.write_text(content)
    print(f"{len(result)} cases passed response, volume and residual checks")


if __name__ == "__main__":
    main()

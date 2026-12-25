#!/usr/bin/env python3
"""Audit matched current-build 3D MMA control and scaled runs."""
import argparse
import json
from pathlib import Path

from check_mma_line_search_3d import audit


def locate(directory):
    summaries = list(directory.glob("*.optimization.json"))
    if len(summaries) != 1:
        raise ValueError("expected one optimization summary")
    return summaries[0].name.removesuffix(".optimization.json")


def compare(control, scaled):
    names = [locate(control), locate(scaled)]
    cases = [json.loads((directory / (name+".resolved.json")).read_text())
             for directory, name in zip((control, scaled), names, strict=True)]
    for key in ("physics", "benchmark", "dimension", "optimizer", "formulation",
                "mesh", "material", "load", "response", "constraints",
                "solver_options", "operator_representation", "domain_regions"):
        if cases[0].get(key) != cases[1].get(key):
            raise ValueError(f"unmatched {key}")
    options = [case["optimization"].copy() for case in cases]
    if options[0].pop("mma_scaled_regularization", False) or not options[1].pop("mma_scaled_regularization", False):
        raise ValueError("expected control and scaled options")
    if options[0] != options[1]:
        raise ValueError("unmatched optimization options")
    summaries = [json.loads((directory / (name+".optimization.json")).read_text())
                 for directory, name in zip((control, scaled), names, strict=True)]
    if abs(summaries[0]["initial_objective"]-summaries[1]["initial_objective"]) > 1e-9:
        raise ValueError("unmatched initial objective")
    return dict(control=audit(control, names[0], False),
                scaled=audit(scaled, names[1], False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("control", type=Path)
    parser.add_argument("scaled", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(compare(args.control, args.scaled), indent=2, allow_nan=False)+"\n")

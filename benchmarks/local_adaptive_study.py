#!/usr/bin/env python3
"""Compare local heat policies on the saved design from a case run."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=Path, required=True)
    parser.add_argument("--design", type=Path, required=True)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--include-adaptive-hp", action="store_true")
    args = parser.parse_args()
    case = json.loads(args.case.read_text())
    with args.design.open() as stream:
        design = [float(row["design_value"]) for row in csv.DictReader(stream)]
    output = {}
    policies = ["coarse", "local", "adaptive", "uniform", "hp"]
    if args.include_adaptive_hp:
        policies.append("adaptive_hp")
    for policy in policies:
        load_key = "source" if case["physics"] == "heat" else "vertical_traction"
        request = dict(case["mesh"], **case["material"],
                       **{load_key: case["load"][load_key]},
                       filter_radius=case["optimization"]["filter_radius"], design=design,
                       policy=policy)
        option = "--local-" + case["physics"] + "-transfer"
        if "nz" in case["mesh"]:
            option += "-3d"
        with tempfile.NamedTemporaryFile(mode="w", suffix=".json") as stream:
            json.dump(request, stream)
            stream.flush()
            result = json.loads(subprocess.check_output(
                [str(args.executable.resolve()), option, stream.name],
                text=True))
        output[policy] = {k: result[k] for k in (
            "compliance", "volume", "free_residual", "analysis_cells",
            "degrees_of_freedom", "q2_cells")}
        if "selected_parents" in result:
            output[policy]["selected_parents"] = result["selected_parents"]
        if result["free_residual"] > 1e-8:
            raise ValueError("state residual gate failed")
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()

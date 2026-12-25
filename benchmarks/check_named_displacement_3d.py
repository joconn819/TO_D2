#!/usr/bin/env python3
"""Verify independent named 3D compliance and displacement load selections."""
import argparse
from copy import deepcopy
import json
from pathlib import Path
import subprocess
import sys

import numpy as np

from elasticity_3d_q1_reference import solve
from density_grid_3d import read_vtu_density_3d

ROOT = Path(__file__).resolve().parents[1]
CASE = ROOT / "cases/elasticity-named-displacement-constraint-3d.json"


def variants(case_path=CASE):
    base = json.loads(case_path.read_text())
    yield base
    first = deepcopy(base)
    first["name"] = "named-3d-first"
    first["optimization"]["iterations"] = 1
    first["constraints"][0]["upper_bound"] = 31.5
    yield first
    for mode in ("reordered", "reweighted", "other-constraint", "other-objective", "relaxed"):
        case = deepcopy(first)
        case["name"] = "named-3d-" + mode
        if mode == "reordered":
            case["load"]["cases"].reverse()
        elif mode == "reweighted":
            for load, weight in zip(case["load"]["cases"], (.9, .1), strict=True):
                load["weight"] = weight
        elif mode == "other-constraint":
            case["constraints"][0]["load_case"] = base["load"]["objective_case"]
        elif mode == "other-objective":
            case["load"]["objective_case"] = base["constraints"][0]["load_case"]
        else:
            case["constraints"][0]["upper_bound"] = 100.
        yield case


def run(directory, backend, case_path=CASE):
    directory.mkdir(parents=True, exist_ok=True)
    for case in variants(case_path):
        path = directory / (case["name"] + ".json")
        path.write_text(json.dumps(case, indent=2)+"\n")
        subprocess.run([sys.executable, str(ROOT/"tools/topd2.py"), "run", str(path),
                        "--backend", backend, "--executable",
                        str(ROOT/f"build/repo-{backend}/projection-bin/topd2"),
                        "--output-dir", str(directory)], check=True, stdout=subprocess.DEVNULL,
                       timeout=180)


def verify(directory, case_path=CASE):
    reports, fields = {}, {}
    for case in variants(case_path):
        name = case["name"]
        prefix = directory / name
        summary = json.loads(Path(str(prefix)+".optimization.json").read_text())
        density = np.asarray(read_vtu_density_3d(Path(str(prefix)+".vtu")).density)
        fields[name] = density
        spec = case["constraints"][0]
        native = summary["response_constraints"][0]
        if (summary["objective_case"] != case["load"]["objective_case"] or
                native["load_case"] != spec["load_case"] or
                summary["iterations"] != case["optimization"]["iterations"]):
            raise ValueError("scope or iteration mismatch")
        gaps = []
        for phase, field in (("initial", np.full_like(density, .4)), ("final", density)):
            states = {}
            for load in case["load"]["cases"]:
                ref = solve(dict(case, load=load), field, point=spec["point"])
                if ref["relative_free_residual"] > 1e-8:
                    raise ValueError("independent state residual")
                states[load["name"]] = ref
            for entry in summary["load_case_responses"]:
                expected = states[entry["name"]]["compliance"]
                gaps.append(abs(entry[phase+"_compliance"]-expected)/max(1., abs(expected)))
            expected = states[case["load"]["objective_case"]]["compliance"]
            gaps.append(abs(summary[phase+"_objective"]-expected)/max(1., abs(expected)))
            displacement = np.linalg.norm(states[spec["load_case"]]["point_displacement"])
            gaps.append(abs(native[phase]-displacement)/max(1., displacement))
        if max(gaps) > 2e-6:
            raise ValueError(f"independent response mismatch {name}: {max(gaps)}")
        if name == next(variants(case_path))["name"]:
            if (native["normalized_final_residual"] > 1e-5 or
                    summary["volume_fraction"] > case["optimization"]["volume_fraction"]+.001 or
                    summary["final_objective"] >= summary["initial_objective"]):
                raise ValueError("base case failed feasibility or objective descent")
        reports[name] = dict(max_relative_error=float(max(gaps)),
                             final_constraint_residual=native["normalized_final_residual"])
    reference = fields["named-3d-first"]
    for mode in ("reordered", "reweighted", "other-constraint", "other-objective", "relaxed"):
        gap = float(np.max(abs(fields["named-3d-"+mode]-reference)))
        if (mode in ("reordered", "reweighted") and gap > 1e-6 or
                mode in ("other-constraint", "other-objective", "relaxed") and gap < 1e-5):
            raise ValueError(f"scope control {mode}: {gap}")
        reports["named-3d-"+mode]["density_difference"] = gap
    return reports


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--run", choices=("serial", "cuda"))
    parser.add_argument("--case", type=Path, default=CASE)
    args = parser.parse_args()
    if args.run:
        run(args.directory, args.run, args.case)
    report = verify(args.directory, args.case)
    (args.directory/"verification.json").write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps(report, indent=2))

#!/usr/bin/env python3
"""Check named-load scope controls with bounded eight-update runs."""
import argparse
from copy import deepcopy
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "cases/elasticity-scoped-stress-displacement-tight-3d.json"


def variants():
    base = json.loads(BASE.read_text())
    base["optimization"]["iterations"] = 8
    base["constraints"][1]["upper_bound"] = 1.03
    base["optimization"]["initial_design_file"] = str(
        (BASE.parent / base["optimization"]["initial_design_file"]).resolve())
    for mode in ("baseline", "reordered", "stress-load", "displacement-load",
                 "stress-bound", "displacement-bound", "objective"):
        case = deepcopy(base)
        case["name"] = "scope-control-" + mode
        if mode == "reordered":
            case["load"]["cases"].reverse()
        elif mode == "stress-load":
            case["constraints"][1]["load_case"] = "transverse"
        elif mode == "displacement-load":
            case["constraints"][0]["load_case"] = "compression"
        elif mode == "stress-bound":
            case["constraints"][1]["upper_bound"] = .585
        elif mode == "displacement-bound":
            case["constraints"][0]["upper_bound"] = 44.
        elif mode == "objective":
            case["load"]["objective_case"] = "transverse"
        yield mode, case


def run(backend):
    designs, report = {}, {}
    with tempfile.TemporaryDirectory(prefix="topd2-scope-") as tmp:
        directory = Path(tmp)
        for mode, case in variants():
            case["optimization"]["initial_design_file"] = os.path.relpath(
                case["optimization"]["initial_design_file"], directory)
            path = directory / (case["name"] + ".json")
            path.write_text(json.dumps(case))
            subprocess.run([sys.executable, str(ROOT/"tools/topd2.py"), "run", str(path),
                            "--backend", backend, "--executable",
                            str(ROOT/f"build/repo-{backend}/projection-bin/topd2"),
                            "--output-dir", tmp], check=True, stdout=subprocess.DEVNULL,
                           timeout=180)
            prefix = directory / case["name"]
            summary = json.loads(prefix.with_suffix(".optimization.json").read_text())
            if (summary["objective_case"] != case["load"]["objective_case"] or
                    [c["load_case"] for c in summary["response_constraints"]] !=
                    [c["load_case"] for c in case["constraints"]]):
                raise ValueError(f"incorrect scope {mode}")
            with prefix.with_suffix(".design.csv").open() as stream:
                designs[mode] = [float(row["design_value"]) for row in csv.DictReader(stream)]
        for mode, values in designs.items():
            gap = max(abs(a-b) for a, b in zip(values, designs["baseline"], strict=True))
            if mode == "reordered" and gap > 1e-6:
                raise ValueError(f"reordering changed design: {gap}")
            if mode not in ("baseline", "reordered") and gap < 1e-5:
                raise ValueError(f"scope control did not change design: {mode} {gap}")
            report[mode] = {"maximum_raw_design_difference": gap}
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--backend", choices=("serial", "cuda"), required=True)
    print(json.dumps(run(parser.parse_args().backend), indent=2))

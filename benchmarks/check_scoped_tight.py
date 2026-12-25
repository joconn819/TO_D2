#!/usr/bin/env python3
"""Check both active scoped constraints after a reproducible warm start."""
import argparse
import json
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np

from check_elasticity_load_scopes import check, compare
from check_native_ab import responses

ROOT = Path(__file__).resolve().parents[1]
CASE = ROOT/"cases/elasticity-compression-transverse-tight-2d.json"
SEED_CASE = ROOT/"cases/elasticity-compression-transverse-scoped-2d.json"


def run(directory, backend):
    directory.mkdir(parents=True, exist_ok=True)
    executable = ROOT/f"build/repo-{backend}/projection-bin/topd2"
    for case in (SEED_CASE, CASE):
        subprocess.run([sys.executable, ROOT/"tools/topd2.py", "run", case, "--backend", backend,
                        "--executable", executable, "--output-dir", directory],
                       check=True, timeout=180, stdout=subprocess.DEVNULL)
    first = directory/"first-step"
    (first/"initial-designs").mkdir(parents=True, exist_ok=True)
    shutil.copyfile(ROOT/"cases/initial-designs/compression-transverse-80.json",
                    first/"initial-designs/compression-transverse-80.json")
    case = json.loads(CASE.read_text())
    case["name"] = "scoped-tight-first"
    case["optimization"]["iterations"] = 1
    (first/"case.json").write_text(json.dumps(case, indent=2)+"\n")
    subprocess.run([sys.executable, ROOT/"tools/topd2.py", "run", first/"case.json",
                    "--backend", backend, "--executable", executable, "--output-dir", first],
                   check=True, timeout=180, stdout=subprocess.DEVNULL)


def verify(directory):
    case = json.loads(CASE.read_text())
    report = check(case, directory, response_fn=responses)
    if any(abs(report["residuals"][c["type"]]) > 1e-4 for c in case["constraints"]):
        raise ValueError("both final response constraints must be active")
    seed = json.loads((ROOT/"cases"/case["optimization"]["initial_design_file"]).read_text())
    regenerated = json.loads((directory/(json.loads(SEED_CASE.read_text())["name"]+".design.json")).read_text())
    if np.max(np.abs(np.array(seed["values"])-regenerated["values"])) > 1e-6:
        raise ValueError("regenerated seed differs from archived seed")
    first = directory/"first-step"
    first_case = json.loads((first/"case.json").read_text())
    first_report = check(first_case, first, first=True, response_fn=responses)
    if max(abs(v) for v in first_report["model_residuals"]) > 1e-7:
        raise ValueError("first MMA subproblem must exercise both response bounds")
    report["first_step_field_error"] = first_report["field_error"]
    report["first_step_model_residuals"] = first_report["model_residuals"]
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--run", choices=("serial", "cuda"))
    parser.add_argument("--compare", type=Path)
    args = parser.parse_args()
    if args.run:
        run(args.directory, args.run)
    if args.compare:
        case = json.loads(CASE.read_text())
        report = compare(args.directory, args.compare, lambda: iter([(case, "run")]))
        # VTU density output is single precision.
        if max(next(iter(report.values())).values()) > 1e-7:
            raise ValueError("backend comparison failed")
    else:
        report = verify(args.directory)
    print(json.dumps(report, indent=2, allow_nan=False))

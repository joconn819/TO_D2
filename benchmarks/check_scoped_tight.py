#!/usr/bin/env python3
"""Check both active scoped constraints after a reproducible warm start."""
import argparse
import json
from pathlib import Path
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


def verify(directory):
    case = json.loads(CASE.read_text())
    report = check(case, directory, response_fn=responses)
    if any(abs(report["residuals"][c["type"]]) > 1e-4 for c in case["constraints"]):
        raise ValueError("both final response constraints must be active")
    seed = json.loads((ROOT/"cases"/case["optimization"]["initial_design_file"]).read_text())
    regenerated = json.loads((directory/(json.loads(SEED_CASE.read_text())["name"]+".design.json")).read_text())
    if np.max(np.abs(np.array(seed["values"])-regenerated["values"])) > 1e-6:
        raise ValueError("regenerated seed differs from archived seed")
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

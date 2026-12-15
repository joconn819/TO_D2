#!/usr/bin/env python3
"""Screen OC move limits on a smaller fixed-radius cantilever."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import resource
import signal
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "cases/c3-convergence-extended/c3-convergence-extended-elasticity-2d-default.json"


def limit_memory():
    _, hard = resource.getrlimit(resource.RLIMIT_AS)
    limit = 4 * 1024**3 if hard == resource.RLIM_INFINITY else min(hard, 4 * 1024**3)
    resource.setrlimit(resource.RLIMIT_AS, (limit, limit))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    executable = args.executable.resolve()
    executable_hash = hashlib.sha256(executable.read_bytes()).hexdigest()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               DEAL_II_NUM_THREADS="1", KOKKOS_NUM_THREADS="1")
    records = []
    for move in (.1, .05, .03, .02):
        if hashlib.sha256(executable.read_bytes()).hexdigest() != executable_hash:
            raise RuntimeError("executable changed during the screen")
        case = json.loads(BASE.read_text())
        name = f"oc-screen-{str(move).replace('.', 'p')}"
        case["name"] = name
        case["mesh"].update(nx=128, ny=64)
        case["optimization"].update(iterations=350, move_limit=move)
        case["outputs"]["density_field"] = "none"
        case_path = output / f"{name}.json"
        case_path.write_text(json.dumps(case, indent=2) + "\n")
        command = [sys.executable, str(ROOT / "tools/topd2.py"), "run", str(case_path),
                   "--executable", str(executable), "--output-dir", str(output / "runs")]
        start = time.monotonic()
        process = subprocess.Popen(command, env=env, stdout=subprocess.PIPE,
                                   stderr=subprocess.PIPE, text=True,
                                   start_new_session=True, preexec_fn=limit_memory)
        try:
            _, error = process.communicate(timeout=3600)
        except subprocess.TimeoutExpired:
            os.killpg(process.pid, signal.SIGKILL)
            process.communicate()
            raise RuntimeError(f"{name} exceeded the 3600-second budget")
        if process.returncode:
            raise RuntimeError(f"{name} failed: {error}")
        if hashlib.sha256(executable.read_bytes()).hexdigest() != executable_hash:
            raise RuntimeError("executable changed during the screen")
        prefix = output / "runs" / name
        summary = json.loads(Path(str(prefix) + ".optimization.json").read_text())
        with Path(str(prefix) + ".csv").open(newline="") as stream:
            last = list(csv.DictReader(stream))[-1]
        records.append({
            "move_limit": move, "iterations": summary["iterations"],
            "stop_reason": summary["stop_reason"], "objective": summary["final_objective"],
            "volume_fraction": summary["volume_fraction"],
            "maximum_design_change": float(last["max_design_change"]),
            "elapsed_seconds": time.monotonic() - start,
        })
    (output / "summary.json").write_text(json.dumps({
        "schema_version": 1, "executable_sha256": executable_hash,
        "records": records,
    }, indent=2) + "\n")


if __name__ == "__main__":
    main()

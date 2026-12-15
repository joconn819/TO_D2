#!/usr/bin/env python3
"""Screen move limits on a fixed-radius case."""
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
    parser.add_argument("--base-case", type=Path, default=BASE)
    parser.add_argument("--nx", type=int, default=128)
    parser.add_argument("--ny", type=int, default=64)
    parser.add_argument("--iterations", type=int, default=350)
    parser.add_argument("--moves", type=float, nargs="+", default=[.1, .05, .03, .02])
    args = parser.parse_args()
    if min(args.nx, args.ny, args.iterations) < 1 or any(
            not 0 < move <= 1 for move in args.moves):
        parser.error("mesh sizes, iterations, and move limits must be positive")
    if len(set(args.moves)) != len(args.moves):
        parser.error("move limits must be unique")
    executable = args.executable.resolve()
    executable_hash = hashlib.sha256(executable.read_bytes()).hexdigest()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               DEAL_II_NUM_THREADS="1", KOKKOS_NUM_THREADS="1")
    base_case = json.loads(args.base_case.read_text())
    records = []
    for move in args.moves:
        if hashlib.sha256(executable.read_bytes()).hexdigest() != executable_hash:
            raise RuntimeError("executable changed during the screen")
        case = json.loads(json.dumps(base_case))
        optimizer = case["optimizer"].lower()
        name = f"{optimizer}-screen-{str(move).replace('.', 'p')}"
        case["name"] = name
        case["mesh"].update(nx=args.nx, ny=args.ny)
        case["optimization"].update(iterations=args.iterations, move_limit=move)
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
            records.append({"move_limit": move, "stop_reason": "time_limit",
                            "elapsed_seconds": time.monotonic() - start})
            continue
        if process.returncode:
            records.append({"move_limit": move, "stop_reason": "execution_failed",
                            "return_code": process.returncode, "error": error,
                            "elapsed_seconds": time.monotonic() - start})
            continue
        if hashlib.sha256(executable.read_bytes()).hexdigest() != executable_hash:
            raise RuntimeError("executable changed during the screen")
        prefix = output / "runs" / name
        summary = json.loads(Path(str(prefix) + ".optimization.json").read_text())
        with Path(str(prefix) + ".csv").open(newline="") as stream:
            last = list(csv.DictReader(stream))[-1]
        with Path(str(prefix) + ".linear-solves.csv").open(newline="") as stream:
            maximum_residual = max(float(row["relative_true_residual"])
                                   for row in csv.DictReader(stream))
        records.append({
            "move_limit": move, "iterations": summary["iterations"],
            "stop_reason": summary["stop_reason"], "objective": summary["final_objective"],
            "volume_fraction": summary["volume_fraction"],
            "maximum_design_change": float(last["max_design_change"]),
            "maximum_true_residual": maximum_residual,
            "elapsed_seconds": time.monotonic() - start,
        })
    (output / "summary.json").write_text(json.dumps({
        "schema_version": 1, "executable_sha256": executable_hash,
        "base_case": str(args.base_case.resolve()),
        "mesh": [args.nx, args.ny], "iteration_cap": args.iterations,
        "records": records,
    }, indent=2) + "\n")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Run preflighted Stage 2.C.3 probes sequentially within fixed limits."""

import argparse
import json
import os
from pathlib import Path
import resource
import signal
import subprocess
import sys
import time


ROOT = Path(__file__).resolve().parents[1]


def limit_memory():
    limit = 4 * 1024**3
    resource.setrlimit(resource.RLIMIT_AS, (limit, limit))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("schedule", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--max-runs", type=int, default=0)
    parser.add_argument("--output-cadence", choices=("optimization_only", "normal"),
                        default="optimization_only")
    args = parser.parse_args()
    schedule = json.loads((args.schedule / "schedule.json").read_text())
    args.output.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               DEAL_II_NUM_THREADS="1", KOKKOS_NUM_THREADS="1")
    grids = [item["selected"] for item in schedule.values()]
    attempted = 0
    for index in range(max(map(len, grids), default=0)):
        for grid in grids:
            if index >= len(grid):
                continue
            case = args.schedule / grid[index]["case"]
            name = case.stem
            run_dir = args.output / name
            status_path = args.output / f"{name}.execution.json"
            if status_path.exists():
                continue
            if run_dir.exists():
                raise RuntimeError(f"unrecorded run directory exists: {run_dir}")
            command = [
                sys.executable, str(ROOT / "tools/scale_runner.py"), "run", str(case),
                "--executable", str(args.executable.resolve()), "--run-id", name,
                "--tier", "large_cpu", "--output-dir", str(args.output.resolve()),
                "--output-cadence", args.output_cadence,
                "--manifest-output", str(run_dir / "scale-manifest.json"),
            ]
            start = time.monotonic()
            with (args.output / f"{name}.log").open("w") as log:
                process = subprocess.Popen(
                    command, cwd=ROOT, env=env, stdout=log, stderr=subprocess.STDOUT,
                    start_new_session=True, preexec_fn=limit_memory)
                timed_out = False
                try:
                    code = process.wait(timeout=360)
                except subprocess.TimeoutExpired:
                    timed_out = True
                    os.killpg(process.pid, signal.SIGKILL)
                    code = process.wait()
            result = {"case": case.name, "return_code": code, "timed_out": timed_out,
                      "elapsed_seconds": time.monotonic() - start,
                      "command": command}
            status_path.write_text(json.dumps(result, indent=2) + "\n")
            print(f"{name} {'timeout' if timed_out else code} "
                  f"{result['elapsed_seconds']:.1f}s", flush=True)
            attempted += 1
            if args.max_runs and attempted >= args.max_runs:
                return


if __name__ == "__main__":
    main()

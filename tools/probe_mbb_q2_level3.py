#!/usr/bin/env python3
"""Bound the experimental Q2 half-MBB level 3 solid memory probe."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import resource
import signal
import subprocess
import time


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--executable", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    root = Path(__file__).resolve().parents[1]
    profile = root/"docs/assets/data/mbb-threshold-solid-60x20/q1-design-q2-level2-solid/profile.json"
    output, exe = args.output.resolve(), args.executable.resolve()
    output.mkdir(parents=True, exist_ok=False)
    command = [str(exe), "--solid-mbb-profile", str(profile), "--solid-output",
               str(output/"reanalysis.json"), "--young-modulus", "1", "--poisson-ratio", "0.3",
               "--point-force", "-1", "--solid-fe-degree", "2", "--solid-refinement-level", "3",
               "--q2-mbb-memory-probe", "true", "--linear-solver", "SparseDirectUMFPACK",
               "--solver-tolerance", "1e-10", "--solver-max-iterations", "1000"]
    def limit():
        resource.setrlimit(resource.RLIMIT_AS, (4*1024**3, 4*1024**3))
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", DEAL_II_NUM_THREADS="1")
    start = time.monotonic()
    timed_out = False
    with (output/"run.log").open("w") as log:
        proc = subprocess.Popen(["/usr/bin/time", "-v", "-o", str(output/"resource.txt"), *command],
                                stdout=log, stderr=subprocess.STDOUT, env=env,
                                preexec_fn=limit, start_new_session=True)
        try:
            code = proc.wait(timeout=180)
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
            code, timed_out = 124, True
    record = dict(command=command, executable_sha256=sha(exe), profile_sha256=sha(profile),
                  memory_limit_bytes=4*1024**3, seconds_limit=180, threads=1,
                  return_code=code, timed_out=timed_out, elapsed_seconds=time.monotonic()-start)
    if code == 0:
        result = json.loads((output/"reanalysis.json").read_text())
        record["equilibrium_passed"] = all(result[k] <= 1e-8 for k in (
            "relative_free_residual", "relative_vertical_force_imbalance"))
    (output/"execution.json").write_text(json.dumps(record, indent=2)+"\n")
    print(json.dumps(record, indent=2))
    return 0 if code == 0 and record.get("equilibrium_passed") else 1


if __name__ == "__main__":
    raise SystemExit(main())

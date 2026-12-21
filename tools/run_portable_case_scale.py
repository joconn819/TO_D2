#!/usr/bin/env python3
"""Run a bounded production portable heat case at the Stage 2 scale tiers."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import time

from run_portable_q1 import DEVICE_LIMIT, HOST_LIMIT, device_rss, host_rss

ROOT = Path(__file__).resolve().parents[1]
CASES = {
    "heat": {
        2: "heat-uniform-square-center-sink-512x256-matrix-free-20-update.json",
        3: "heat-volume-to-sink-3d-40cubed.json",
    },
    "elasticity": {
        2: "elasticity-cantilever-512x256-portable-20-update.json",
        3: "elasticity-cantilever-64x32x32-assembled.json",
    },
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def descendants(pid):
    pending = [pid]
    found = []
    while pending:
        current = pending.pop()
        found.append(current)
        try:
            children = Path(f"/proc/{current}/task/{current}/children").read_text()
            pending.extend(map(int, children.split()))
        except (OSError, ValueError):
            pass
    return found


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--executable", required=True, type=Path)
    p.add_argument("--backend", required=True, choices=("serial", "cuda"))
    p.add_argument("--physics", default="heat", choices=sorted(CASES))
    p.add_argument("--dimension", required=True, type=int, choices=(2, 3))
    p.add_argument("--updates", required=True, type=int, choices=(1, 20))
    p.add_argument("--pilot", type=Path)
    p.add_argument("--output", required=True, type=Path)
    a = p.parse_args()
    exe = a.executable.resolve()
    source = ROOT / "cases" / CASES[a.physics][a.dimension]
    identity = dict(executable_sha256=sha(exe), source_sha256=sha(source),
                    dimension=a.dimension, backend=a.backend, physics=a.physics)
    if a.updates == 20:
        if not a.pilot:
            p.error("20 updates require a passing pilot")
        pilot = json.loads(a.pilot.read_text())
        if (not pilot["accepted"] or pilot["updates"] != 1 or
                any(pilot.get(k, "heat" if k == "physics" else None) != v
                    for k, v in identity.items()) or
                pilot["elapsed_seconds"] * 20 > 3600):
            p.error("pilot differs, failed, or projects beyond the full-run budget")
    a.output.mkdir(parents=True, exist_ok=False)
    case = json.loads(source.read_text())
    case.setdefault("name", source.stem)
    case["operator_representation"] = "matrix_free_portable"
    case["optimization"]["iterations"] = a.updates
    case["optimization"]["change_tolerance"] = 0.
    case["backend"] = a.backend
    case_path = (a.output / "case.json").resolve()
    case_path.write_text(json.dumps(case, indent=2) + "\n")
    output = (a.output / "outputs").resolve()
    command = [sys.executable, str(ROOT / "tools/topd2.py"), "run", str(case_path),
               "--executable", str(exe), "--backend", a.backend, "--output-dir", str(output)]
    env = os.environ.copy()
    env.update(OMP_NUM_THREADS="1", DEAL_II_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               KOKKOS_NUM_THREADS="1")
    cap = 600 if a.updates == 1 else 3600
    peak_host = peak_device = 0
    stop = None
    start = time.monotonic()
    with (a.output / "run.log").open("w") as log:
        proc = subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT,
                                env=env, start_new_session=True)
        while proc.poll() is None:
            for pid in descendants(proc.pid):
                try:
                    if Path(f"/proc/{pid}/exe").resolve() != exe:
                        continue
                except OSError:
                    continue
                peak_host = max(peak_host, host_rss(pid))
                if a.backend == "cuda":
                    peak_device = max(peak_device, device_rss(pid))
            if (time.monotonic()-start > cap or peak_host > HOST_LIMIT or
                    peak_device > DEVICE_LIMIT):
                stop = "time or sampled memory budget exceeded"
                os.killpg(proc.pid, signal.SIGKILL)
                break
            time.sleep(.5)
        code = proc.wait()
    elapsed = time.monotonic()-start
    rows = []
    residuals = []
    volume = None
    try:
        import csv
        with (output / f"{case['name']}.csv").open(newline="") as stream:
            rows = list(csv.DictReader(stream))
        with (output / f"{case['name']}.linear-solves.csv").open(newline="") as stream:
            residuals = [float(r["relative_true_residual"]) for r in csv.DictReader(stream)]
        volume = max(float(r["volume_fraction"]) for r in rows)
    except (OSError, KeyError, ValueError):
        stop = stop or "missing or invalid output"
    accepted = (code == 0 and stop is None and peak_host > 0 and
                (a.backend != "cuda" or peak_device > 0) and
                len(rows) == a.updates+1 and bool(residuals) and
                all(0 <= r <= case.get("solver_options", {}).get("relative_tolerance", 1e-10)
                    for r in residuals) and volume is not None and volume <= .400000001)
    result = dict(**identity, updates=a.updates, command=command, return_code=code,
                  stop=stop, elapsed_seconds=elapsed, time_limit_seconds=cap,
                  peak_host_bytes=peak_host, sampled_peak_device_bytes=peak_device,
                  host_limit_bytes=HOST_LIMIT, device_limit_bytes=DEVICE_LIMIT,
                  completed_states=len(rows), max_residual=max(residuals, default=None),
                  max_volume=volume, accepted=accepted)
    (a.output / "execution.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))
    if not accepted:
        raise SystemExit(1)


if __name__ == "__main__":
    main()

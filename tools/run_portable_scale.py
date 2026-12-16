#!/usr/bin/env python3
"""Run one bounded portable Q1 scale probe; require a passing pilot for 20 updates."""
import argparse
import json
import math
import os
from pathlib import Path
import re
import signal
import subprocess
import time
from run_portable_q1 import child_pid, host_rss, device_rss, digest, HOST_LIMIT, DEVICE_LIMIT


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--executable", required=True, type=Path)
    p.add_argument("--physics", required=True, choices=("heat", "elasticity"))
    p.add_argument("--backend", required=True, choices=("serial", "cuda"))
    p.add_argument("--dimension", required=True, type=int, choices=(2, 3))
    p.add_argument("--updates", required=True, type=int, choices=(1, 20))
    p.add_argument("--stack", choices=("default", "high-cost"), default="default")
    p.add_argument("--export-fields", action="store_true")
    p.add_argument("--pilot", type=Path)
    p.add_argument("--output", required=True, type=Path)
    a = p.parse_args()
    exe = a.executable.resolve()
    sha = digest(exe)
    if a.updates == 20:
        if not a.pilot:
            p.error("20 updates require a passing pilot record")
        pilot = json.loads(a.pilot.read_text())
        if (not pilot["accepted"] or pilot["updates"] != 1 or
            (pilot["physics"], pilot["backend"], pilot["dimension"], pilot["executable_sha256"],
             pilot.get("stack", "default"), pilot.get("export_fields", False)) !=
            (a.physics, a.backend, a.dimension, sha, a.stack, a.export_fields) or
            pilot["elapsed_seconds"]*20 > 3600):
            p.error("pilot failed, differs from this run, or projects beyond the budget")
    a.output.mkdir(parents=True, exist_ok=False)
    cap = 600 if a.updates == 1 else 3600
    env = os.environ.copy()
    env.pop("DISPLAY", None)
    env.pop("XAUTHORITY", None)
    env.update(HWLOC_COMPONENTS="-gl", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    command = [str(exe), "--scale", str(a.updates), "--dimension", str(a.dimension)]
    if a.export_fields:
        command.append(str((a.output / "fields").resolve()))
    if a.stack == "high-cost":
        radius = 2/256 if a.dimension == 2 else (2/40 if a.physics == "heat" else 2/32)
        command.extend(["--optimizer", "mma", "--filter-radius", str(radius),
                        "--projection-beta", "1", "--projection-final", "8",
                        "--projection-steps", "1", "--robust-offset", "0.1",
                        "--material", "simp", "--material-parameter", "1",
                        "--material-final", "3", "--material-steps", "1",
                        "--regularization", "phase-field", "--profile-transfers"])
    peak_host = peak_device = 0
    reason = None
    start = time.monotonic()
    with (a.output/"run.log").open("w") as log:
        proc = subprocess.Popen(["/usr/bin/time", "-v", "-o", str(a.output/"run.time"),
                                 "stdbuf", "-oL", *command], stdout=log,
                                stderr=subprocess.STDOUT, env=env, start_new_session=True)
        while proc.poll() is None:
            if pid := child_pid(proc.pid):
                peak_host = max(peak_host, host_rss(pid))
                if a.backend == "cuda":
                    peak_device = max(peak_device, device_rss(pid))
            if time.monotonic()-start > cap or peak_host > HOST_LIMIT or peak_device > DEVICE_LIMIT:
                reason = "time or sampled memory budget exceeded"
                os.killpg(proc.pid, signal.SIGKILL)
                break
            time.sleep(.1)
        code = proc.wait()
    timing = a.output/"run.time"
    if timing.exists():
        if m := re.search(r"Maximum resident set size \(kbytes\):\s+(\d+)", timing.read_text()):
            peak_host = max(peak_host, int(m[1])*1024)
    text = (a.output/"run.log").read_text()
    rows = re.findall(r"dim=(\d+) iteration=(\d+) compliance=(\S+) residual=(\S+) cg=(\d+)", text)
    volume = re.search(r"max_volume=(\S+)", text)
    execution_space = "execution_space=Cuda" if a.backend == "cuda" else "execution_space=Serial"
    accepted = (code == 0 and reason is None and peak_host <= HOST_LIMIT and
                peak_device <= DEVICE_LIMIT and len(rows) == a.updates+1 and
                (a.backend != "cuda" or peak_device > 0) and execution_space in text and
                (not a.export_fields or
                 (a.output/"fields"/f"{a.physics}-{a.dimension}d.vtu").is_file()) and
                all(int(d) == a.dimension and int(i) == j and math.isfinite(float(f)) and
                    float(f) > 0 and math.isfinite(float(r)) and 0 <= float(r) <= 1e-10
                    for j, (d, i, f, r, _) in enumerate(rows)) and
                volume is not None and float(volume[1]) <= .4000000001)
    if accepted and a.export_fields and a.stack == "high-cost":
        from check_portable_robust_fields import check
        try:
            field_check = check(a.output/"fields"/f"{a.physics}-{a.dimension}d.vtu", allow_slack=True)
            (a.output/"field-check.json").write_text(json.dumps(field_check, indent=2)+"\n")
        except (ValueError, KeyError, OSError) as error:
            accepted = False
            reason = f"exported field check failed: {error}"
    result = dict(physics=a.physics, backend=a.backend, dimension=a.dimension, updates=a.updates,
                  stack=a.stack, export_fields=a.export_fields,
                  command=command, executable_sha256=sha, return_code=code, stop=reason,
                  elapsed_seconds=time.monotonic()-start, time_limit_seconds=cap,
                  peak_host_bytes=peak_host, sampled_peak_device_bytes=peak_device,
                  host_limit_bytes=HOST_LIMIT, device_limit_bytes=DEVICE_LIMIT,
                  completed_states=len(rows), accepted=accepted)
    (a.output/"execution.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))
    if not accepted:
        raise SystemExit(1)


if __name__ == "__main__":
    main()

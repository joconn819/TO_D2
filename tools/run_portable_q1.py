#!/usr/bin/env python3
"""Run and archive the bounded Serial/CUDA portable Q1 fixtures."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import signal
import subprocess
import time

ROOT = Path(__file__).resolve().parents[1]
TIME_LIMIT = 120
HOST_LIMIT = 4 * 1024**3
DEVICE_LIMIT = 6 * 1024**3


def command_output(command):
    return subprocess.check_output(command, text=True, stderr=subprocess.DEVNULL).strip()


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def child_pid(pid):
    try:
        children = Path(f"/proc/{pid}/task/{pid}/children").read_text().split()
        return int(children[0]) if children else None
    except (OSError, ValueError):
        return None


def host_rss(pid):
    try:
        status = Path(f"/proc/{pid}/status").read_text()
        match = re.search(r"^VmHWM:\s+(\d+) kB", status, re.M)
        return int(match[1])*1024 if match else 0
    except OSError:
        return 0


def device_rss(pid):
    try:
        rows = command_output(["nvidia-smi", "--query-compute-apps=pid,used_gpu_memory",
                               "--format=csv,noheader,nounits"])
        return sum(int(row.split(",")[1].strip())*1024**2
                   for row in rows.splitlines()
                   if row.split(",")[0].strip() == str(pid))
    except (OSError, ValueError, subprocess.CalledProcessError):
        return 0


def run(exe, backend, physics, root, env, jacobi=False, filter_radius=0., projection_beta=0.,
        regularization=None, material="simp", material_parameter=3., material_final=None,
        material_steps=0, robust_offset=0., optimizer="oc", projection_final=None, projection_steps=0,
        sensitivity_filter=False, profile_transfers=False):
    name = f"{physics}-{backend}"
    fields = root / f"{name}-fields"
    command = [str(exe), str(fields)]
    if jacobi:
        command.append("--jacobi")
    if sensitivity_filter:
        command.append("--sensitivity-filter")
    if profile_transfers:
        command.append("--profile-transfers")
    command.extend(["--optimizer", optimizer])
    if filter_radius:
        command.extend(["--filter-radius", str(filter_radius)])
    if projection_beta:
        command.extend(["--projection-beta", str(projection_beta)])
    if projection_steps:
        command.extend(["--projection-final", str(projection_final), "--projection-steps", str(projection_steps)])
    if robust_offset:
        command.extend(["--robust-offset", str(robust_offset)])
    if regularization:
        command.extend(["--regularization", regularization])
    command.extend(["--material", material, "--material-parameter", str(material_parameter)])
    if material_steps:
        command.extend(["--material-final", str(material_final), "--material-steps", str(material_steps)])
    log = root / f"{name}.log"
    timing = root / f"{name}.time"
    peak_host = peak_device = 0
    reason = None
    start = time.monotonic()
    with log.open("w") as stream:
        p = subprocess.Popen(["/usr/bin/time", "-v", "-o", str(timing), *command],
                             stdout=stream, stderr=subprocess.STDOUT, env=env,
                             start_new_session=True)
        while p.poll() is None:
            pid = child_pid(p.pid)
            if pid:
                peak_host = max(peak_host, host_rss(pid))
                if backend == "cuda":
                    peak_device = max(peak_device, device_rss(pid))
            if time.monotonic()-start > TIME_LIMIT or peak_host > HOST_LIMIT or peak_device > DEVICE_LIMIT:
                reason = "time or sampled memory budget exceeded"
                os.killpg(p.pid, signal.SIGKILL)
                break
            time.sleep(.05)
        code = p.wait()
    if timing.exists():
        match = re.search(r"Maximum resident set size \(kbytes\):\s+(\d+)", timing.read_text())
        if match:
            peak_host = max(peak_host, int(match[1])*1024)
    record = dict(command=command, executable_sha256=digest(exe), return_code=code,
                  elapsed_seconds=time.monotonic()-start, stop=reason,
                  peak_host_bytes=peak_host, sampled_peak_device_bytes=peak_device)
    (root / f"{name}.execution.json").write_text(json.dumps(record, indent=2)+"\n")
    return code == 0 and reason is None and peak_host <= HOST_LIMIT


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for backend in ("serial", "cuda"):
        for physics in ("heat", "elasticity"):
            parser.add_argument(f"--{physics}-{backend}", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--jacobi", action="store_true")
    parser.add_argument("--sensitivity-filter", action="store_true")
    parser.add_argument("--profile-transfers", action="store_true")
    parser.add_argument("--optimizer", choices=("oc", "mma"), default="oc")
    parser.add_argument("--filter-radius", type=float, default=0.)
    parser.add_argument("--projection-beta", type=float, default=0.)
    parser.add_argument("--projection-final", type=float)
    parser.add_argument("--projection-steps", type=int, default=0)
    parser.add_argument("--robust-offset", type=float, default=0.)
    parser.add_argument("--regularization", choices=("gradient", "double-well", "phase-field"))
    parser.add_argument("--material", choices=("simp", "ramp"), default="simp")
    parser.add_argument("--material-parameter", type=float, default=3.)
    parser.add_argument("--material-final", type=float)
    parser.add_argument("--material-steps", type=int, default=0)
    args = parser.parse_args()
    if not 0. <= args.filter_radius < float("inf"):
        parser.error("filter radius must be finite and nonnegative")
    if args.sensitivity_filter and (not args.filter_radius or args.projection_beta):
        parser.error("sensitivity filtering requires a positive radius and no projection")
    if not (args.projection_beta == 0. or 1. <= args.projection_beta <= 8.):
        parser.error("projection beta must be zero or in [1, 8]")
    if ((args.projection_final is None) != (args.projection_steps == 0) or
        not 0 <= args.projection_steps <= 20 or
        (args.projection_final is not None and
         (not args.projection_beta or not 1. <= args.projection_final <= 8.))):
        parser.error("projection continuation requires beta, a final value in [1, 8], and 1 to 20 steps")
    if not (args.robust_offset == 0. or
            (0. < args.robust_offset <= .2 and args.projection_beta > 0.)):
        parser.error("robust offset requires projection beta and must be in (0, 0.2]")
    low, high = (1., 8.) if args.material == "simp" else (0., 20.)
    if not low <= args.material_parameter <= high:
        parser.error("material parameter outside supported range")
    if ((args.material_final is None) != (args.material_steps == 0) or
        not 0 <= args.material_steps <= 20 or
        (args.material_final is not None and not low <= args.material_final <= high)):
        parser.error("continuation requires an in-range final parameter and 1 to 20 steps")
    root = args.output.resolve()
    root.mkdir(parents=True, exist_ok=False)
    gpu = command_output(["nvidia-smi", "--query-gpu=name,memory.total,driver_version",
                          "--format=csv,noheader"])
    provenance = dict(source_revision=command_output(["git", "-C", str(ROOT), "rev-parse", "HEAD"]),
                      source_dirty=bool(command_output(["git", "-C", str(ROOT), "status", "--porcelain"])),
                      gpu=gpu, time_limit_seconds=TIME_LIMIT, host_limit_bytes=HOST_LIMIT,
                      device_limit_bytes=DEVICE_LIMIT, device_sampling="nvidia-smi process samples; may miss peaks",
                      threads=1, jacobi=args.jacobi, filter_radius=args.filter_radius,
                      projection_beta=args.projection_beta, projection_final=args.projection_final,
                      projection_steps=args.projection_steps, sensitivity_filter=args.sensitivity_filter,
                      profile_transfers=args.profile_transfers, regularization=args.regularization,
                      material=args.material, material_parameter=args.material_parameter,
                      material_final=args.material_final, material_steps=args.material_steps,
                      robust_offset=args.robust_offset, optimizer=args.optimizer)
    (root / "environment.json").write_text(json.dumps(provenance, indent=2)+"\n")
    env = os.environ.copy()
    env.pop("DISPLAY", None)
    env.pop("XAUTHORITY", None)
    env.update(HWLOC_COMPONENTS="-gl", OMP_NUM_THREADS="1")
    ok = True
    for physics in ("heat", "elasticity"):
        for backend in ("serial", "cuda"):
            exe = getattr(args, f"{physics}_{backend}").resolve()
            ok = run(exe, backend, physics, root, env, args.jacobi, args.filter_radius,
                     args.projection_beta, args.regularization, args.material, args.material_parameter,
                     args.material_final, args.material_steps, args.robust_offset,
                     args.optimizer, args.projection_final, args.projection_steps,
                     args.sensitivity_filter, args.profile_transfers) and ok
    if not ok:
        raise SystemExit("one or more runs failed; inspect execution records")
    subprocess.run(["python3", str(ROOT / "tools/check_portable_q1.py"),
                    *[item for physics in ("heat", "elasticity") for backend in ("serial", "cuda")
                      for item in (f"--{physics}-{backend}", str(root / f"{physics}-{backend}.log"))],
                    "--output", str(root / "parity.json")], check=True)


if __name__ == "__main__":
    main()

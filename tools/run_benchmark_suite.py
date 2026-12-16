#!/usr/bin/env python3
"""Run the frozen 16-case benchmark index with bounded CPU resources."""
import argparse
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


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--executable", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--case", action="append", help="run only the named benchmark ID")
    args = p.parse_args()
    exe, out = args.executable.resolve(), args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    cases = json.loads((ROOT/"benchmarks/suite-manifest.json").read_text())["cases"]
    if args.case:
        unknown = set(args.case) - {c["id"] for c in cases}
        if unknown:
            raise SystemExit(f"unknown cases: {sorted(unknown)}")
        cases = [c for c in cases if c["id"] in args.case]
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               DEAL_II_NUM_THREADS="1", KOKKOS_NUM_THREADS="1")

    def limit():
        resource.setrlimit(resource.RLIMIT_AS, (4*1024**3, 4*1024**3))

    records = []
    for case in cases:
        path = ROOT/case["case"]
        if hashlib.sha256(path.read_bytes()).hexdigest() != case["case_sha256"]:
            raise SystemExit(f"case hash differs: {path}")
        folder = out/case["id"]
        folder.mkdir()
        command = [sys.executable, str(ROOT/"tools/topd2.py"), "run", str(path),
                   "--executable", str(exe), "--output-dir", str(folder), "--no-realization"]
        start = time.monotonic()
        with (folder/"run.log").open("w") as log:
            proc = subprocess.Popen(["/usr/bin/time", "-v", "-o", str(folder/"resource.txt"),
                                     *command], cwd=ROOT, env=env, stdout=log,
                                    stderr=subprocess.STDOUT, start_new_session=True,
                                    preexec_fn=limit)
            try:
                code = proc.wait(timeout=120)
            except subprocess.TimeoutExpired:
                os.killpg(proc.pid, signal.SIGKILL)
                proc.wait()
                code = 124
        record = dict(id=case["id"], case_sha256=case["case_sha256"], return_code=code, command=command,
                      elapsed_seconds=time.monotonic()-start)
        summaries = list(folder.glob("*.optimization.json"))
        if code == 0 and len(summaries) == 1:
            summary = json.loads(summaries[0].read_text())
            for key in ("initial_objective", "final_objective", "volume_fraction",
                        "iterations", "stop_reason"):
                if key in summary:
                    record[key] = summary[key]
            for key, alias in (("initial_objective", "initial_compliance"),
                               ("final_objective", "final_compliance"),
                               ("volume_fraction", "final_active_volume_fraction")):
                if key not in record and alias in summary:
                    record[key] = summary[alias]
            if "final_ks_von_mises_stress" in summary:
                record["final_ks_von_mises_stress"] = summary["final_ks_von_mises_stress"]
        records.append(record)
        print(case["id"], code, flush=True)
    result = dict(source_revision=subprocess.check_output(
                      ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
                  source_worktree_dirty=bool(subprocess.check_output(
                      ["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
                  executable_sha256=hashlib.sha256(exe.read_bytes()).hexdigest(),
                  memory_limit_bytes=4*1024**3, seconds_per_case=120, threads=1, runs=records)
    (out/"summary.json").write_text(json.dumps(result, indent=2)+"\n")
    return 0 if all(r["return_code"] == 0 for r in records) else 1


if __name__ == "__main__":
    raise SystemExit(main())

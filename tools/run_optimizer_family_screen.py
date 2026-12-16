#!/usr/bin/env python3
"""Run bounded matched cantilever optimizer screens and attempt solid realization."""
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--filtered", action="store_true", help="use physical filters and separate continuous/binary material laws")
    parser.add_argument("--resume", action="store_true", help="reuse completed optimization and geometry records")
    args = parser.parse_args()
    source, executable, output = (p.resolve() for p in (args.source, args.executable, args.output))
    if args.resume:
        previous = json.loads((output/"summary.json").read_text())
        digest = hashlib.sha256(executable.read_bytes()).hexdigest()
        if previous["executable_sha256"] != digest:
            raise SystemExit("cannot resume with a different executable")
    output.mkdir(parents=True, exist_ok=args.resume)
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               DEAL_II_NUM_THREADS="1", KOKKOS_NUM_THREADS="1")

    def limit():
        resource.setrlimit(resource.RLIMIT_AS, (4*1024**3, 4*1024**3))

    def execute(command, folder, label):
        with (folder/(label+".log")).open("w") as log:
            proc = subprocess.Popen(["/usr/bin/time", "-v", "-o", str(folder/(label+".time")),
                                     *command], cwd=source, env=env, stdout=log,
                                    stderr=subprocess.STDOUT, start_new_session=True, preexec_fn=limit)
            try:
                return proc.wait(timeout=120)
            except subprocess.TimeoutExpired:
                os.killpg(proc.pid, signal.SIGKILL)
                proc.wait()
                return 124

    base = json.loads((source/"cases/beso-cantilever-2d.json").read_text())
    records = []
    for nx, ny in ((16, 8), (32, 16)):
        for optimizer in ("OC", "MMA", "GCMMA", "ESO", "BESO", "BESO_CONNECTED"):
            name = f"{nx}x{ny}-{optimizer.lower()}"
            folder = output/name
            folder.mkdir(exist_ok=args.resume)
            case = json.loads(json.dumps(base))
            case.update(name=name, optimizer=optimizer, linear_solver="SparseDirectUMFPACK")
            case["mesh"].update(nx=nx, ny=ny)
            case["optimization"].update(design_filter="identity", filter_radius=0.0,
                                         iterations=40, change_tolerance=0.0)
            if args.filtered:
                binary = optimizer in ("ESO", "BESO", "BESO_CONNECTED")
                case["optimization"].update(
                    design_filter="one_field_sensitivity" if binary else "two_field_density",
                    filter_radius=0.15, penalty=1.0 if binary else 3.0,
                    penalty_final=1.0 if binary else 3.0,
                    minimum_density=0.0 if binary else 0.001)
            case["realization"] = dict(enabled=True, threshold=0.5, extrusion_thickness=0.05,
                units="m", attachments=[
                    dict(name="clamp-left", kind="support", side="left", start=0, end=ny-1),
                    dict(name="traction-right", kind="load", side="right",
                         start=int(0.65*ny), end=min(ny-1, int(0.85*ny)))])
            config = folder/"input.json"
            config_text = json.dumps(case, indent=2)+"\n"
            if config.exists() and config.read_text() != config_text:
                raise SystemExit(f"input differs: {config}")
            config.write_text(config_text)
            command = [sys.executable, str(source/"tools/topd2.py"), "run", str(config),
                       "--executable", str(executable), "--output-dir", str(folder),
                       "--no-realization"]
            summary_path = folder/(name+".optimization.json")
            code = 0 if args.resume and summary_path.exists() else execute(command, folder, "optimization")
            record = dict(name=name, optimizer=optimizer, return_code=code, command=command)
            if code == 0:
                summary = json.loads((folder/(name+".optimization.json")).read_text())
                with (folder/(name+".csv")).open() as stream:
                    history = list(csv.DictReader(stream))
                record.update(initial=summary["initial_objective"], final=summary["final_objective"],
                              volume=summary["volume_fraction"], stop=summary["stop_reason"],
                              iterations=summary["iterations"],
                              gray_fraction=float(history[-1]["gray_fraction"]))
                realization = [sys.executable, str(source/"tools/topd2.py"), "realize", str(config),
                               "--density-field", str(folder/(name+".vtu")), "--output-dir", str(folder)]
                rc = execute(realization, folder, "realization")
                record["realization_return_code"] = rc
                if rc == 0:
                    record["geometry"] = json.loads((folder/(name+".realization.json")).read_text())["validation"]
                    solid_command = [str(executable), "--solid-profile", str(folder/(name+".profile.json")),
                        "--solid-output", str(folder/(name+".reanalysis.json")),
                        "--young-modulus", "1", "--poisson-ratio", "0.3",
                        "--vertical-traction", "-1", "--load-patch-y-center", "0.75",
                        "--load-patch-y-width", "0.2", "--linear-solver", "SparseDirectUMFPACK",
                        "--solver-tolerance", "1e-8", "--solver-max-iterations", "5000"]
                    solid_rc = execute(solid_command, folder, "solid")
                    record["solid_return_code"] = solid_rc
                    if solid_rc == 0:
                        record["solid"] = json.loads((folder/(name+".reanalysis.json")).read_text())
            records.append(record)
            print(name, code, record.get("realization_return_code"), flush=True)
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=source, text=True).strip()
    summary = dict(source_revision=revision,
                   executable_sha256=hashlib.sha256(executable.read_bytes()).hexdigest(),
                   memory_limit_bytes=4*1024**3, seconds_per_command=120, threads=1, runs=records)
    (output/"summary.json").write_text(json.dumps(summary, indent=2)+"\n")
    return 0 if all(r["return_code"] == 0 for r in records) else 1


if __name__ == "__main__":
    raise SystemExit(main())

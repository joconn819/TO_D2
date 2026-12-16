#!/usr/bin/env python3
"""Run matched, bounded NAND/SAND mesh screens for heat and elasticity."""
import argparse
import copy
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
    parser.add_argument("--convergence", action="store_true",
                        help="run the finer mesh to its optimizer stop or bounded iteration cap")
    args = parser.parse_args()
    source, executable, output = (p.resolve() for p in (args.source, args.executable, args.output))
    output.mkdir(parents=True, exist_ok=False)
    env = dict(os.environ, OMP_NUM_THREADS="1", DEAL_II_NUM_THREADS="1",
               KOKKOS_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    def limit():
        resource.setrlimit(resource.RLIMIT_AS, (4*1024**3, 4*1024**3))
    records = []
    for physics in ("heat", "elasticity"):
        base = source/"cases"/("sand-sqp-heat-2d.json" if physics == "heat" else
                               "sand-sqp-elasticity-2d-8x4.json")
        meshes = ((16, 8),) if args.convergence else ((8, 4), (16, 8))
        for nx, ny in meshes:
            for formulation in ("NAND", "SAND"):
                case = copy.deepcopy(json.loads(base.read_text()))
                name = f"{physics}-{nx}x{ny}-{formulation.lower()}"
                case["name"] = name
                case["formulation"] = formulation
                case["optimizer"] = "OC" if formulation == "NAND" else "SAND_SQP"
                case["mesh"].update(nx=nx, ny=ny)
                case["optimization"].update(iterations=5, move_limit=0.05,
                                            change_tolerance=0.0)
                if args.convergence:
                    case["optimization"].update(
                        iterations=2000 if formulation == "SAND" else 500,
                        change_tolerance=0.0 if formulation == "SAND" else 0.01)
                folder = output/name
                folder.mkdir()
                config = folder/"input.json"
                config.write_text(json.dumps(case, indent=2)+"\n")
                command = [sys.executable, str(source/"tools/topd2.py"), "run", str(config),
                           "--executable", str(executable), "--output-dir", str(folder),
                           "--density-output", "none", "--design-output", "none", "--no-realization"]
                with (folder/"run.log").open("w") as log:
                    proc = subprocess.Popen(["/usr/bin/time", "-v", "-o", str(folder/"resource.txt"),
                                             *command], cwd=source, env=env, stdout=log,
                                            stderr=subprocess.STDOUT, start_new_session=True,
                                            preexec_fn=limit)
                    try:
                        code = proc.wait(timeout=600)
                    except subprocess.TimeoutExpired:
                        os.killpg(proc.pid, signal.SIGKILL)
                        proc.wait()
                        code = 124
                record = dict(name=name, return_code=code, command=command)
                if code == 0:
                    result = json.loads((folder/(name+".optimization.json")).read_text())
                    with (folder/(name+".csv")).open() as stream:
                        history = list(csv.DictReader(stream))
                    record.update(initial=result["initial_objective"], final=result["final_objective"],
                                  volume=result["volume_fraction"], stop=result["stop_reason"],
                                  iterations=result["iterations"],
                                  maximum_history_volume=max(float(row["volume_fraction"]) for row in history))
                    if formulation == "SAND":
                        diag = result["sand_diagnostics"]
                        record.update(pde_residual=diag["pde_residual_inf"],
                                      stationarity=diag["projected_stationarity"],
                                      independent_state_gap=diag["independent_state_gap_inf"],
                                      maximum_kkt_dimension=diag["maximum_kkt_dimension"],
                                      qp_seconds=diag["qp_solve_seconds"])
                        if "independent_nand_reanalysis" in diag:
                            record["independent_compliance_gap"] = diag["independent_nand_reanalysis"]["relative_compliance_gap"]
                records.append(record)
                print(name, code, flush=True)
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=source, text=True).strip()
    summary = dict(source_revision=revision,
                   executable_sha256=hashlib.sha256(executable.read_bytes()).hexdigest(),
                   memory_limit_bytes=4*1024**3, seconds_per_run=600, threads=1, runs=records)
    (output/"summary.json").write_text(json.dumps(summary, indent=2)+"\n")
    for physics in ("heat", "elasticity"):
        for mesh in (("16x8",) if args.convergence else ("8x4", "16x8")):
            pair = [r for r in records if r["name"].startswith(f"{physics}-{mesh}-")]
            if len(pair) != 2 or any(r["return_code"] for r in pair):
                return 1
            if abs(pair[0]["initial"]-pair[1]["initial"]) > 1e-8*max(1, abs(pair[0]["initial"])):
                return 1
            if any(r["volume"] > 0.400001 or r["final"] > r["initial"] for r in pair):
                return 1
            if args.convergence and (pair[0]["stop"] != "change_tolerance" or
                                     pair[1]["stop"] != "feasible_and_stationary"):
                return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

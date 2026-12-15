#!/usr/bin/env python3
"""Run the small optimization option matrix sequentially on available backends."""

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import resource
import subprocess
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
CASE_DIR = ROOT / "cases"
RUN_CASE = ROOT / "tools/topd2.py"
OUTPUT_CHECK = ROOT / "tests/check_case_outputs.py"
PARITY_CHECK = ROOT / "tests/check_backend_parity.py"
PARITY_COLUMNS = (
    "objective", "compliance", "volume_fraction", "max_design_change",
    "material_parameter", "projection_beta", "gray_fraction",
)
APPLICATION_SOURCE_PATHS = (
    "App", "Design", "Models", "Optimizers", "Responses", "Solvers",
    "cases", "CMakeLists.txt", "tools/case_config.py", "tools/topd2.py",
)


def memory_limit_preexec(limit_bytes):
    def apply_limit():
        _, inherited_hard = resource.getrlimit(resource.RLIMIT_AS)
        limit = (min(limit_bytes, inherited_hard)
                 if inherited_hard != resource.RLIM_INFINITY else limit_bytes)
        resource.setrlimit(resource.RLIMIT_AS, (limit, limit))

    return apply_limit


def application_source_has_worktree_changes():
    status = subprocess.check_output(
        ["git", "status", "--porcelain", "--untracked-files=all", "--",
         *APPLICATION_SOURCE_PATHS],
        cwd=ROOT,
        text=True,
    )
    return bool(status.strip())


def load_history(path):
    with path.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise RuntimeError(f"empty optimization history: {path}")
    return rows


def run_command(command, *, cwd, env, limit_bytes, timeout, label):
    result = subprocess.run(
        command,
        cwd=cwd,
        env=env,
        capture_output=True,
        text=True,
        timeout=timeout,
        preexec_fn=memory_limit_preexec(limit_bytes),
    )
    if result.returncode != 0:
        raise RuntimeError(
            f"{label} failed with exit code {result.returncode}\n"
            f"stdout:\n{result.stdout[-3000:]}\n"
            f"stderr:\n{result.stderr[-5000:]}"
        )
    return result


def summarize_run(case_path, output_dir, backend):
    prefix = output_dir / case_path.stem
    rows = load_history(Path(f"{prefix}.csv"))
    resolved = json.loads(Path(f"{prefix}.resolved.json").read_text())
    solve_path = Path(f"{prefix}.linear-solves.csv")
    solve_rows = (
        list(csv.DictReader(solve_path.open(newline="", encoding="utf-8")))
        if solve_path.is_file() else []
    )
    max_residual = (
        max(float(row["relative_true_residual"]) for row in solve_rows)
        if solve_rows else None
    )
    objective_column = "objective" if "objective" in rows[0] else "compliance"
    case_hash = hashlib.sha256(case_path.read_bytes()).hexdigest()
    return {
        "backend": backend,
        "input_sha256": case_hash,
        "mesh": resolved["mesh"],
        "dimension": resolved["dimension"],
        "physics": resolved["physics"],
        "benchmark": resolved["benchmark"],
        "optimizer": resolved["optimizer"],
        "linear_solver": resolved["linear_solver"],
        "operator_representation": resolved["operator_representation"],
        "filter_storage": resolved["optimization"]["filter_storage"],
        "iteration_count": len(rows) - 1,
        "initial_objective": float(rows[0][objective_column]),
        "final_objective": float(rows[-1][objective_column]),
        "final_volume_fraction": float(rows[-1]["volume_fraction"]),
        "final_gray_fraction": float(rows[-1]["gray_fraction"]),
        "linear_solve_record_count": len(solve_rows),
        "maximum_recomputed_relative_residual": max_residual,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument(
        "--backends", nargs="+", choices=("serial", "cuda"), default=["serial"]
    )
    parser.add_argument("--memory-cap-gib", type=float, default=8.0)
    parser.add_argument("--summary-json", type=Path)
    args = parser.parse_args()
    if not sys.platform.startswith("linux"):
        parser.error("the bounded-memory case matrix currently requires Linux")
    if not math.isfinite(args.memory_cap_gib) or args.memory_cap_gib <= 0:
        parser.error("--memory-cap-gib must be positive and finite")

    executable = args.executable.resolve()
    output_root = args.output_dir.resolve()
    output_root.mkdir(parents=True, exist_ok=True)
    limit_bytes = int(args.memory_cap_gib * 1024**3)
    env = os.environ.copy()
    env.setdefault("DEAL_II_NUM_THREADS", "1")
    env.setdefault("OMP_NUM_THREADS", "1")
    case_paths = sorted(CASE_DIR.glob("test-*.json"))
    if not case_paths:
        raise RuntimeError(f"no test-*.json cases found under {CASE_DIR}")

    all_runs = {backend: {} for backend in args.backends}
    skipped = []
    start = time.monotonic()
    total = len(case_paths)
    for backend in args.backends:
        for case_index, case_path in enumerate(case_paths, start=1):
            case = json.loads(case_path.read_text(encoding="utf-8"))
            if backend == "cuda" and case.get("operator_representation") == "matrix_free_cpu":
                skipped.append({
                    "case": case_path.name,
                    "backend": backend,
                    "reason": "matrix_free_cpu is a Serial-only operator",
                })
                print(f"SKIP {backend} {case_path.name}: native MatrixFree is CPU-only", flush=True)
                continue

            output_dir = output_root / backend / case_path.stem
            command = [
                sys.executable, str(RUN_CASE), "run", str(case_path),
                "--executable", str(executable), "--backend", backend,
                "--output-dir", str(output_dir),
            ]
            result = run_command(
                command, cwd=ROOT, env=env, limit_bytes=limit_bytes,
                timeout=240, label=f"{backend} run for {case_path.name}",
            )
            (output_dir / "runner.stdout.log").write_text(result.stdout, encoding="utf-8")
            (output_dir / "runner.stderr.log").write_text(result.stderr, encoding="utf-8")
            run_command(
                [sys.executable, str(OUTPUT_CHECK), str(output_dir / case_path.stem)],
                cwd=ROOT, env=env, limit_bytes=limit_bytes, timeout=60,
                label=f"output check for {backend} {case_path.name}",
            )
            all_runs[backend][case_path.stem] = summarize_run(
                case_path, output_dir, backend
            )
            completed = len(all_runs[backend])
            print(
                f"PASS {backend} {completed}/{total} {case_path.name}",
                flush=True,
            )

    parity = {}
    if "serial" in all_runs and "cuda" in all_runs:
        for case_path in case_paths:
            stem = case_path.stem
            if stem not in all_runs["serial"] or stem not in all_runs["cuda"]:
                continue
            serial_prefix = output_root / "serial" / stem / stem
            cuda_prefix = output_root / "cuda" / stem / stem
            run_command(
                [sys.executable, str(PARITY_CHECK), f"{serial_prefix}.csv", f"{cuda_prefix}.csv"],
                cwd=ROOT, env=env, limit_bytes=limit_bytes, timeout=60,
                label=f"CPU/CUDA parity for {case_path.name}",
            )
            serial_rows = load_history(Path(f"{serial_prefix}.csv"))
            cuda_rows = load_history(Path(f"{cuda_prefix}.csv"))
            deltas = []
            for serial_row, cuda_row in zip(serial_rows, cuda_rows):
                for column in PARITY_COLUMNS:
                    if column in serial_row:
                        deltas.append(abs(float(serial_row[column]) - float(cuda_row[column])))
            parity[stem] = {"status": "passed", "maximum_absolute_history_difference": max(deltas, default=0.0)}
            print(f"PASS parity {case_path.name}", flush=True)

    summary = {
        "schema_version": 1,
        "suite": "optimization_case_option_matrix",
        "classification": "small integration and backend-parity smoke cases; not academic reference benchmarks",
        "source": {
            "base_commit": subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True
            ).strip(),
            "working_tree_changes_included":
                application_source_has_worktree_changes(),
        },
        "case_count": total,
        "run_counts": {backend: len(runs) for backend, runs in all_runs.items()},
        "backend_skips": skipped,
        "cpu_cuda_parity": parity,
        "memory_cap_bytes_per_application": limit_bytes,
        "elapsed_wall_seconds": time.monotonic() - start,
        "cases": all_runs,
    }
    if args.summary_json:
        summary_path = args.summary_json.resolve()
        summary_path.parent.mkdir(parents=True, exist_ok=True)
        summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    parity_count = len(parity)
    print(
        f"PASS matrix: {summary['run_counts']} backend runs; "
        f"{parity_count} CPU/CUDA parity pairs; {len(skipped)} backend skips; "
        f"{summary['elapsed_wall_seconds']:.1f}s",
        flush=True,
    )


if __name__ == "__main__":
    try:
        main()
    except (RuntimeError, subprocess.TimeoutExpired, OSError) as error:
        print(error, file=sys.stderr)
        raise SystemExit(1)

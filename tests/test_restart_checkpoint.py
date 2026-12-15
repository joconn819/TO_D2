#!/usr/bin/env python3
"""Compare an MMA/RAMP restart with an uninterrupted small cantilever run."""
import copy
import csv
import json
import math
import os
import re
import resource
import shutil
import signal
import struct
import subprocess
import sys
import time
from pathlib import Path


def run(command, root, env, backend):
    def limit_memory():
        # CUDA reserves a large virtual address range; RSS for this 512-cell
        # fixture remains small, so allow extra VAS while retaining a cap.
        limit = (16 if backend == "cuda" else 8) * 1024**3
        _, inherited_hard = resource.getrlimit(resource.RLIMIT_AS)
        if inherited_hard != resource.RLIM_INFINITY:
            limit = min(limit, inherited_hard)
        resource.setrlimit(resource.RLIMIT_AS, (limit, limit))

    completed = subprocess.run(
        command, cwd=root, env=env, text=True, capture_output=True,
        preexec_fn=limit_memory,
    )
    if completed.returncode != 0:
        raise RuntimeError(
            f"command failed ({completed.returncode}): {' '.join(command)}\n"
            f"stdout:\n{completed.stdout}\nstderr:\n{completed.stderr}"
        )
    return completed


def compare_json(expected, actual, path="summary"):
    if isinstance(expected, dict):
        if expected.keys() != actual.keys():
            raise RuntimeError(f"resumed {path} keys differ")
        for key in expected:
            compare_json(expected[key], actual[key], f"{path}.{key}")
    elif isinstance(expected, list):
        if len(expected) != len(actual):
            raise RuntimeError(f"resumed {path} length differs")
        for index, (left, right) in enumerate(zip(expected, actual)):
            compare_json(left, right, f"{path}[{index}]")
    elif isinstance(expected, float):
        if not math.isclose(expected, actual, rel_tol=1e-10, abs_tol=1e-12):
            raise RuntimeError(f"resumed {path} differs: {expected} vs {actual}")
    elif expected != actual:
        raise RuntimeError(f"resumed {path} differs: {expected} vs {actual}")


def compare_csv(expected_path, actual_path):
    with expected_path.open(newline="") as stream:
        expected_reader = csv.DictReader(stream, skipinitialspace=True)
        expected_rows = list(expected_reader)
        fields = expected_reader.fieldnames
    with actual_path.open(newline="") as stream:
        actual_reader = csv.DictReader(stream, skipinitialspace=True)
        actual_rows = list(actual_reader)
        if actual_reader.fieldnames != fields:
            raise RuntimeError(f"resumed CSV columns differ: {actual_path.name}")
    if len(expected_rows) != len(actual_rows):
        raise RuntimeError(f"resumed CSV row count differs: {actual_path.name}")
    labels = {"phase", "material_interpolation", "solve_role"}
    variable_timing = {"preconditioner_setup_seconds", "preconditioner_apply_seconds"}
    for row_index, (left, right) in enumerate(zip(expected_rows, actual_rows)):
        for field in fields:
            if field in variable_timing:
                continue
            a, b = left[field].strip(), right[field].strip()
            if field in labels or field in {"evaluation", "optimization_iteration",
                                             "iteration", "iterations"}:
                if a != b:
                    raise RuntimeError(
                        f"resumed CSV {field} differs at row {row_index}: {a} vs {b}"
                    )
            elif not math.isclose(float(a), float(b), rel_tol=1e-10,
                                  abs_tol=1e-12):
                raise RuntimeError(
                    f"resumed CSV {field} differs at row {row_index}: {a} vs {b}"
                )


def main():
    root = Path(__file__).resolve().parents[1]
    case_path = Path(sys.argv[1]).resolve()
    executable = Path(sys.argv[2]).resolve()
    work = Path(sys.argv[3]).resolve()
    backend = sys.argv[4] if len(sys.argv) > 4 else "serial"
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    case = json.loads(case_path.read_text())

    env = os.environ.copy()
    env.update({"OMP_NUM_THREADS": "1", "DEAL_II_NUM_THREADS": "1",
                "KOKKOS_NUM_THREADS": "1"})
    runner = [sys.executable, str(root / "tools/topd2.py"), "run"]
    uninterrupted_dir = work / "uninterrupted"
    first_dir = work / "interrupted"
    resumed_dir = work / "resumed"
    checkpoint = work / "restart.bin"

    backend_args = ["--backend", backend]
    run(runner + [str(case_path), "--executable", str(executable),
                  *backend_args,
                  "--output-dir", str(uninterrupted_dir)], root, env, backend)
    command = runner + [str(case_path), "--executable", str(executable),
                        *backend_args, "--output-dir", str(first_dir),
                        "--checkpoint-file", str(checkpoint)]

    def limit_memory():
        limit = (16 if backend == "cuda" else 8) * 1024**3
        _, inherited_hard = resource.getrlimit(resource.RLIMIT_AS)
        if inherited_hard != resource.RLIM_INFINITY:
            limit = min(limit, inherited_hard)
        resource.setrlimit(resource.RLIMIT_AS, (limit, limit))

    interrupted = subprocess.Popen(
        command, cwd=root, env=env, text=True, stdout=subprocess.PIPE,
        stderr=subprocess.PIPE, preexec_fn=limit_memory, start_new_session=True,
    )
    completed_updates = 0
    deadline = time.monotonic() + 30.0
    while time.monotonic() < deadline:
        if checkpoint.is_file():
            raw = checkpoint.read_bytes()
            if len(raw) >= 96 and raw[:8] == b"TOD2CP01":
                completed_updates = struct.unpack_from("<I", raw, 92)[0]
                if completed_updates >= 5:
                    os.killpg(interrupted.pid, signal.SIGTERM)
                    break
        if interrupted.poll() is not None:
            stdout, stderr = interrupted.communicate()
            raise RuntimeError(
                "optimization finished before the checkpoint interruption point\n"
                f"stdout:\n{stdout}\nstderr:\n{stderr}"
            )
        time.sleep(0.001)
    else:
        os.killpg(interrupted.pid, signal.SIGTERM)
        interrupted.communicate()
        raise RuntimeError("timed out waiting for an optimization checkpoint")
    interrupted.communicate(timeout=10)
    if not 5 <= completed_updates < case["optimization"]["iterations"]:
        raise RuntimeError(
            f"checkpoint pause landed at unexpected update {completed_updates}"
        )
    if not checkpoint.is_file():
        raise RuntimeError("interrupted run did not retain its checkpoint")
    checkpoint_at_interruption = work / "checkpoint-at-interruption.bin"
    shutil.copy2(checkpoint, checkpoint_at_interruption)
    (work / "interruption.json").write_text(json.dumps({
        "completed_updates": completed_updates,
        "requested_updates": case["optimization"]["iterations"],
        "process_terminated_by_signal": True,
    }, indent=2) + "\n")
    run(runner + [str(case_path), "--executable", str(executable),
                  *backend_args,
                  "--output-dir", str(resumed_dir), "--resume-from",
                  str(checkpoint_at_interruption), "--checkpoint-file",
                  str(checkpoint)], root, env, backend)

    stem = case["name"]
    for suffix in (".csv", ".optimization.json", ".linear-solves.csv"):
        expected = uninterrupted_dir / f"{stem}{suffix}"
        actual = resumed_dir / f"{stem}{suffix}"
        if suffix == ".optimization.json":
            compare_json(json.loads(expected.read_text()),
                         json.loads(actual.read_text()))
        else:
            compare_csv(expected, actual)
    expected_vtu = (uninterrupted_dir / f"{stem}.vtu").read_text()
    actual_vtu = (resumed_dir / f"{stem}.vtu").read_text()
    timestamp = re.compile(r"#This file was generated by the deal\.II library on .*?\n")
    if timestamp.sub("# generated-at\n", expected_vtu) != \
       timestamp.sub("# generated-at\n", actual_vtu):
        raise RuntimeError("resumed density VTU differs from uninterrupted run")

    incompatible = copy.deepcopy(case)
    incompatible["mesh"]["width"] *= 1.01
    incompatible_path = work / "incompatible-identity.json"
    incompatible_path.write_text(json.dumps(incompatible))
    mismatch_dir = work / "mismatch"
    mismatch = subprocess.run(
        runner + [str(incompatible_path), "--executable", str(executable),
                  *backend_args,
                  "--output-dir", str(mismatch_dir), "--resume-from",
                  str(checkpoint)], cwd=root, env=env, text=True,
        capture_output=True,
    )
    mismatch_dir.mkdir(parents=True, exist_ok=True)
    (mismatch_dir / "preflight-result.json").write_text(json.dumps({
        "return_code": mismatch.returncode,
        "stdout": mismatch.stdout,
        "stderr": mismatch.stderr,
    }, indent=2) + "\n")
    if mismatch.returncode == 0 or "identity mismatch" not in mismatch.stderr:
        raise RuntimeError(
            "incompatible checkpoint did not fail at identity preflight: "
            f"{mismatch.stdout}\n{mismatch.stderr}"
        )
    if list(mismatch_dir.glob("*.csv")):
        raise RuntimeError("incompatible checkpoint reached optimization output")

    scale_case = copy.deepcopy(case)
    scale_case["backend"] = backend
    scale_case_path = work / "scale-runner-case.json"
    scale_case_path.write_text(json.dumps(scale_case))
    scale_output = work / "scale-runner-output"
    scale_checkpoint = work / "scale-runner-checkpoint.bin"
    scale_manifest_path = work / "scale-runner-manifest.json"
    run([sys.executable, str(root / "tools/scale_runner.py"), "run",
         str(scale_case_path), "--executable", str(executable),
         "--run-id", "checkpoint-manifest", "--tier", "routine",
         "--output-dir", str(scale_output), "--checkpoint-file",
         str(scale_checkpoint), "--checkpoint-every", "2",
         "--manifest-output", str(scale_manifest_path)], root, env, backend)
    manifest = json.loads(scale_manifest_path.read_text())
    checkpoint_mode = manifest["protocol"]["restart_checkpoint"]
    if (checkpoint_mode != {"enabled": True, "schema_version": 1,
                            "every_updates": 2, "resumed": False} or
            not scale_checkpoint.is_file() or
            "restart_checkpoint" not in manifest["artifacts"] or
            manifest["measurements"]["artifact_bytes"].get(
                "restart_checkpoint") != scale_checkpoint.stat().st_size):
        raise RuntimeError("scale manifest did not capture checkpoint mode/artifact")

    scale_resumed_output = work / "scale-runner-resumed-output"
    scale_resumed_checkpoint = work / "scale-runner-resumed-checkpoint.bin"
    scale_resumed_manifest_path = work / "scale-runner-resumed-manifest.json"
    run([sys.executable, str(root / "tools/scale_runner.py"), "run",
         str(scale_case_path), "--executable", str(executable),
         "--run-id", "checkpoint-resumed-manifest", "--tier", "routine",
         "--output-dir", str(scale_resumed_output), "--checkpoint-file",
         str(scale_resumed_checkpoint), "--resume-from",
         str(checkpoint_at_interruption), "--checkpoint-every", "2",
         "--manifest-output", str(scale_resumed_manifest_path)],
        root, env, backend)
    resumed_manifest = json.loads(scale_resumed_manifest_path.read_text())
    resumed_mode = resumed_manifest["protocol"]["restart_checkpoint"]
    if (resumed_mode != {"enabled": True, "schema_version": 1,
                         "every_updates": 2, "resumed": True} or
            not scale_resumed_checkpoint.is_file() or
            "restart_checkpoint" not in resumed_manifest["artifacts"]):
        raise RuntimeError("scale manifest did not record resumed checkpoint mode")
    print(f"restart checkpoint at update {completed_updates} matches uninterrupted run")


if __name__ == "__main__":
    main()

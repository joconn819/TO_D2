#!/usr/bin/env python3
"""Run bounded fresh-process and repeat convergence cases sequentially."""

import argparse
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time
import xml.etree.ElementTree as ET

from c3_manifest_coverage import accepted
from c3_run_schedule import limit_memory


ROOT = Path(__file__).resolve().parents[1]


def run_case(case, mode, output, executable, env):
    name = f"{case.stem}-{mode}"
    directory = output / name
    status_path = output / f"{name}.execution.json"
    if status_path.exists():
        return json.loads(status_path.read_text())
    if directory.exists():
        raise RuntimeError(f"unrecorded output directory: {directory}")
    cadence = "normal" if case.stem.endswith("-stress") else "optimization_only"
    command = [
        sys.executable, str(ROOT / "tools/scale_runner.py"), "run", str(case),
        "--executable", str(executable), "--run-id", name, "--tier", "large_cpu",
        "--output-dir", str(output), "--output-cadence", cadence,
        "--manifest-output", str(directory / "scale-manifest.json"),
    ]
    start = time.monotonic()
    with (output / f"{name}.log").open("w") as log:
        process = subprocess.Popen(
            command, cwd=ROOT, env=env, stdout=log, stderr=subprocess.STDOUT,
            start_new_session=True, preexec_fn=limit_memory)
        timed_out = False
        try:
            code = process.wait(timeout=3600)
        except subprocess.TimeoutExpired:
            timed_out = True
            os.killpg(process.pid, signal.SIGKILL)
            code = process.wait()
    result = {"case": case.name, "mode": mode, "return_code": code,
              "timed_out": timed_out, "elapsed_seconds": time.monotonic() - start,
              "command": command, "qualified_residual_volume": False}
    manifest_path = directory / "scale-manifest.json"
    if manifest_path.is_file():
        manifest = json.loads(manifest_path.read_text())
        result["qualified_residual_volume"] = accepted(manifest)
        result["measurements"] = {
            key: manifest["measurements"].get(key) for key in (
                "outer_iterations", "stop_reason", "final_objective",
                "final_volume_fraction", "peak_host_rss_bytes",
                "elapsed_wall_seconds", "true_linear_residuals")}
    if cadence == "normal" and code == 0:
        density = directory / f"{case.stem}.vtu"
        try:
            ET.parse(density)
            result["density_vtu_valid_xml"] = True
        except (OSError, ET.ParseError) as error:
            result["density_vtu_valid_xml"] = False
            result["density_error"] = str(error)
    status_path.write_text(json.dumps(result, indent=2) + "\n")
    print(f"{name}: {code}, {result['elapsed_seconds']:.1f}s", flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--fresh-only", action="store_true",
                        help="run exploratory extensions without timing repeats")
    parser.add_argument("--repeat-converged", action="store_true",
                        help="repeat only runs that reach the change tolerance")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               DEAL_II_NUM_THREADS="1", KOKKOS_NUM_THREADS="1")
    comparisons = {}
    for case in sorted(args.cases.glob("*.json")):
        cold = run_case(case, "fresh", args.output, args.executable.resolve(), env)
        if not cold["qualified_residual_volume"]:
            comparisons[case.stem] = {"repeat_skipped": "fresh run did not qualify"}
            continue
        if args.fresh_only:
            comparisons[case.stem] = {"repeat_skipped": "exploratory extension"}
            continue
        if (args.repeat_converged and
                cold.get("measurements", {}).get("stop_reason") != "change_tolerance"):
            comparisons[case.stem] = {"repeat_skipped": "change tolerance not reached"}
            continue
        repeat = run_case(case, "repeat", args.output, args.executable.resolve(), env)
        if not repeat["qualified_residual_volume"]:
            comparisons[case.stem] = {"repeat_qualified": False}
            continue
        paths = [args.output / f"{case.stem}-{mode}" / f"{case.stem}.csv"
                 for mode in ("fresh", "repeat")]
        comparisons[case.stem] = {
            "repeat_qualified": True,
            "history_byte_identical": paths[0].read_bytes() == paths[1].read_bytes(),
        }
    (args.output / "comparisons.json").write_text(
        json.dumps(comparisons, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()

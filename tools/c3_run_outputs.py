#!/usr/bin/env python3
"""Run large in-memory realization probes with bounded process resources."""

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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--executable", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               DEAL_II_NUM_THREADS="1", KOKKOS_NUM_THREADS="1")
    summary = {}
    for case in sorted(args.cases.glob("*.json")):
        case_data = json.loads(case.read_text())
        name = case.stem
        density_mode = case_data.get("outputs", {}).get("density_field", "final")
        if density_mode not in ("final", "none"):
            raise ValueError(f"unsupported density output mode for {name}: {density_mode}")
        directory = args.output / name
        status = args.output / f"{name}.execution.json"
        if status.exists():
            summary[name] = json.loads(status.read_text())
            continue
        command = [
            sys.executable, str(ROOT / "tools/scale_runner.py"), "run", str(case),
            "--executable", str(args.executable.resolve()), "--run-id", name,
            "--tier", "large_cpu", "--output-dir", str(args.output.resolve()),
            "--output-cadence", "normal", "--manifest-output",
            str(directory / "scale-manifest.json"),
        ]
        start = time.monotonic()
        with (args.output / f"{name}.log").open("w") as log:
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
        result = {"return_code": code, "timed_out": timed_out,
                  "elapsed_seconds": time.monotonic() - start, "command": command,
                  "qualified": False}
        manifest = directory / "scale-manifest.json"
        if manifest.is_file():
            result["qualified"] = accepted(json.loads(manifest.read_text()))
        density_vtu = directory / f"{name}.vtu"
        result["density_vtu_expected"] = density_mode == "final"
        result["density_vtu_present"] = density_vtu.is_file()
        result["density_vtu_valid_xml"] = False
        if density_vtu.is_file():
            try:
                ET.parse(density_vtu)
                result["density_vtu_valid_xml"] = True
            except ET.ParseError as error:
                result["density_vtu_error"] = str(error)
        density_ok = (result["density_vtu_present"] ==
                      result["density_vtu_expected"] and
                      (not result["density_vtu_expected"] or
                       result["density_vtu_valid_xml"]))
        for suffix in ("stl", "realization.json", "reanalysis.json"):
            result[suffix] = (directory / f"{name}.{suffix}").is_file()
        result["qualified"] = (result["qualified"] and code == 0 and
                               density_ok and
                               all(result[s] for s in ("stl", "realization.json",
                                                       "reanalysis.json")))
        status.write_text(json.dumps(result, indent=2) + "\n")
        summary[name] = result
        print(f"{name}: code {code}, qualified {result['qualified']}", flush=True)
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()

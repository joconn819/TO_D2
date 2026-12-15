#!/usr/bin/env python3
"""Compare reoptimized local heat policies on one unchanged design grid."""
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
import tempfile
import time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from boundary_attachments import BoundaryAttachment  # noqa: E402
from realization_pipeline import realize_vtu_to_solid  # noqa: E402


def limit_memory():
    _, hard = resource.getrlimit(resource.RLIMIT_AS)
    limit = 4 * 1024**3 if hard == resource.RLIM_INFINITY else min(hard, 4 * 1024**3)
    resource.setrlimit(resource.RLIMIT_AS, (limit, limit))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=Path, default=ROOT / "cases/local-heat-transfer.json")
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    base = json.loads(args.case.read_text())
    nx, ny = base["mesh"]["nx"], base["mesh"]["ny"]
    sink = BoundaryAttachment("left_sink", "sink", "left", tuple((0, j) for j in range(ny)))
    records, masks = {}, {}
    with tempfile.TemporaryDirectory() as temporary:
        for policy in ("coarse", "local", "hp", "uniform", "p"):
            case = dict(base, name=base["name"] + "-" + policy,
                        analysis_refinement={"schedule": [{"iteration": 0, "policy": policy}]})
            path = Path(temporary) / (policy + ".json")
            path.write_text(json.dumps(case))
            start = time.monotonic()
            process = subprocess.Popen(
                [sys.executable, str(ROOT / "tools/topd2.py"), "run", str(path),
                 "--executable", str(args.executable.resolve()),
                 "--output-dir", str(args.output.resolve())],
                stdout=subprocess.DEVNULL, start_new_session=True, preexec_fn=limit_memory)
            try:
                code = process.wait(timeout=3600)
            except subprocess.TimeoutExpired:
                os.killpg(process.pid, signal.SIGKILL)
                process.wait()
                raise RuntimeError(f"{policy} exceeded the 3600-second budget")
            if code:
                raise RuntimeError(f"{policy} failed with exit status {code}")
            prefix = args.output / case["name"]
            summary = json.loads(Path(str(prefix) + ".optimization.json").read_text())
            with Path(str(prefix) + ".csv").open() as stream:
                last = list(csv.DictReader(stream))[-1]
            record = dict(summary, analysis_cells=int(last["analysis_cells"]),
                          degrees_of_freedom=int(last["degrees_of_freedom"]),
                          elapsed_seconds=time.monotonic()-start)
            try:
                result = realize_vtu_to_solid(
                    Path(str(prefix) + ".vtu"), profile_path=Path(str(prefix) + ".profile.json"),
                    stl_path=Path(str(prefix) + ".stl"),
                    record_path=Path(str(prefix) + ".realization.json"),
                    source_run_id=case["name"], units="model_length", threshold=.5,
                    thickness=.05 * base["mesh"]["height"], attachments=(sink,), physics="heat")
                record["realization"] = {"valid": True, "area": result.profile.area,
                                        "attachment_added_cells": result.attachments.added_cells}
                masks[policy] = {(i, j) for j, row in enumerate(result.profile.mask)
                                 for i, kept in enumerate(row) if kept}
            except ValueError as error:
                record["realization"] = {"valid": False, "reason": str(error)}
            records[policy] = record
    overlap = {policy: len(mask & masks["uniform"]) / len(mask | masks["uniform"])
               for policy, mask in masks.items() if "uniform" in masks}
    uniform_prefix = args.output / (base["name"] + "-uniform")
    with Path(str(uniform_prefix) + ".design.csv").open() as stream:
        design = [float(row["design_value"]) for row in csv.DictReader(stream)]
    frozen = {}
    with tempfile.NamedTemporaryFile(mode="w", suffix=".json") as request:
        for policy in records:
            data = dict(base["mesh"], **base["material"], source=base["load"]["source"],
                        filter_radius=base["optimization"]["filter_radius"],
                        policy=policy, design=design)
            request.seek(0)
            request.truncate()
            json.dump(data, request)
            request.flush()
            result = subprocess.run([str(args.executable.resolve()), "--local-heat-transfer",
                                     request.name], capture_output=True, text=True, check=True,
                                    timeout=3600, preexec_fn=limit_memory)
            values = json.loads(result.stdout)
            frozen[policy] = {key: values[key] for key in
                              ("compliance", "free_residual", "degrees_of_freedom")}
    reference = frozen["uniform"]["compliance"]
    for values in frozen.values():
        values["relative_difference_from_uniform"] = abs(values["compliance"]-reference) / reference
    report = dict(schema_version=1, threshold=.5, units="model_length", policies=records,
                  frozen_uniform_design=frozen, realized_cell_overlap_with_uniform=overlap,
                  executable_sha256=hashlib.sha256(args.executable.read_bytes()).hexdigest(),
                  case_sha256=hashlib.sha256(args.case.read_bytes()).hexdigest())
    (args.output / "summary.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()

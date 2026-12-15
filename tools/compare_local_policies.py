#!/usr/bin/env python3
"""Compare reoptimized local analysis policies on one unchanged design grid."""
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
from boundary_attachments_3d import BoundaryAttachment3D  # noqa: E402
from voxel_realization import realize_vtu_to_voxel_solid  # noqa: E402
from realization_pipeline import realize_vtu_to_solid  # noqa: E402


def limit_memory():
    _, hard = resource.getrlimit(resource.RLIMIT_AS)
    limit = 4 * 1024**3 if hard == resource.RLIM_INFINITY else min(hard, 4 * 1024**3)
    resource.setrlimit(resource.RLIMIT_AS, (limit, limit))


def case_attachments(base):
    if "nz" in base["mesh"]:
        left = BoundaryAttachment3D("left_sink" if base["physics"] == "heat" else "left_boundary",
                                    "sink" if base["physics"] == "heat" else "support",
                                    "x_min", {"y": (0., 1.), "z": (0., 1.)})
        return ((left,) if base["physics"] == "heat" else
                (left, BoundaryAttachment3D("right_load", "load", "x_max", {"y": (0., 1.), "z": (0., 1.)})))
    nx, ny = base["mesh"]["nx"], base["mesh"]["ny"]
    left = tuple((0, j) for j in range(ny))
    right = tuple((nx-1, j) for j in range(ny))
    return ((BoundaryAttachment("left_sink", "sink", "left", left),)
            if base["physics"] == "heat" else
            (BoundaryAttachment("left_clamp", "support", "left", left),
             BoundaryAttachment("right_load", "load", "right", right)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=Path, default=ROOT / "cases/local-heat-transfer.json")
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--threshold", type=float, default=.5)
    parser.add_argument("--reuse-results", action="store_true",
                        help="compare existing policy outputs without rerunning optimization")
    args = parser.parse_args()
    if not 0 <= args.threshold <= 1:
        parser.error("threshold must be in [0, 1]")
    args.output.mkdir(parents=True, exist_ok=True)
    base = json.loads(args.case.read_text())
    previous = {}
    if args.reuse_results:
        previous = json.loads((args.output / "summary.json").read_text())
        if (previous["case_sha256"] != hashlib.sha256(args.case.read_bytes()).hexdigest() or
                previous["executable_sha256"] != hashlib.sha256(args.executable.read_bytes()).hexdigest()):
            parser.error("existing results have a different case or executable")
    attachments = case_attachments(base)
    records, masks = {}, {}
    with tempfile.TemporaryDirectory() as temporary:
        for policy in ("coarse", "local", "hp", "uniform", "p"):
            case = dict(base, name=base["name"] + "-" + policy,
                        analysis_refinement={"schedule": [{"iteration": 0, "policy": policy}]})
            path = Path(temporary) / (policy + ".json")
            path.write_text(json.dumps(case))
            start = time.monotonic()
            prefix = args.output / case["name"]
            if args.reuse_results:
                if json.loads(Path(str(prefix) + ".resolved.json").read_text()) != case:
                    raise RuntimeError(f"{policy} case identity differs")
            else:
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
            summary = json.loads(Path(str(prefix) + ".optimization.json").read_text())
            with Path(str(prefix) + ".csv").open() as stream:
                last = list(csv.DictReader(stream))[-1]
            record = dict(summary, analysis_cells=int(last["analysis_cells"]),
                          degrees_of_freedom=int(last["degrees_of_freedom"]),
                          elapsed_seconds=(previous["policies"][policy]["elapsed_seconds"]
                                           if args.reuse_results else time.monotonic()-start))
            try:
                if "nz" in base["mesh"]:
                    mask_path = Path(str(prefix) + ".mask.bin")
                    result = realize_vtu_to_voxel_solid(
                        Path(str(prefix) + ".vtu"), stl_path=Path(str(prefix) + ".stl"),
                        record_path=Path(str(prefix) + ".realization.json"), mask_path=mask_path,
                        source_run_id=case["name"], units="model_length", threshold=args.threshold,
                        attachments=attachments)
                    geometry = result.record["geometry"]
                    record["realization"] = {
                        "valid": True, "volume": geometry["enclosed_volume"],
                        "attachment_added_cells": sum(a["added_cells"] for a in result.record["attachments"])}
                    masks[policy] = {i for i, kept in enumerate(mask_path.read_bytes()) if kept}
                else:
                    result = realize_vtu_to_solid(
                        Path(str(prefix) + ".vtu"), profile_path=Path(str(prefix) + ".profile.json"),
                        stl_path=Path(str(prefix) + ".stl"),
                        record_path=Path(str(prefix) + ".realization.json"),
                        source_run_id=case["name"], units="model_length", threshold=args.threshold,
                        thickness=.05 * base["mesh"]["height"], attachments=attachments,
                        physics=base["physics"])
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
            load = ({"source": base["load"]["source"]} if base["physics"] == "heat" else
                    {"vertical_traction": base["load"]["vertical_traction"]})
            data = dict(base["mesh"], **base["material"], **load,
                        filter_radius=base["optimization"]["filter_radius"],
                        policy=policy, design=design)
            request.seek(0)
            request.truncate()
            json.dump(data, request)
            request.flush()
            result = subprocess.run([str(args.executable.resolve()),
                                     "--local-" + base["physics"] + "-transfer" +
                                     ("-3d" if "nz" in base["mesh"] else ""), request.name], capture_output=True, text=True, check=True,
                                    timeout=3600, preexec_fn=limit_memory)
            values = json.loads(result.stdout)
            frozen[policy] = {key: values[key] for key in
                              ("compliance", "free_residual", "degrees_of_freedom")}
    reference = frozen["uniform"]["compliance"]
    for values in frozen.values():
        values["relative_difference_from_uniform"] = abs(values["compliance"]-reference) / reference
    report = dict(schema_version=1, threshold=args.threshold, units="model_length", policies=records,
                  frozen_uniform_design=frozen, realized_cell_overlap_with_uniform=overlap,
                  executable_sha256=hashlib.sha256(args.executable.read_bytes()).hexdigest(),
                  case_sha256=hashlib.sha256(args.case.read_bytes()).hexdigest())
    (args.output / "summary.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()

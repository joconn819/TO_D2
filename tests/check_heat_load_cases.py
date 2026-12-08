#!/usr/bin/env python3
"""Check aggregated heat-source outputs, design change, and CPU/CUDA parity."""
import base64
import csv
import json
import math
from pathlib import Path
import struct
import sys
import xml.etree.ElementTree as ET
import zlib

if len(sys.argv) not in {4, 5} or sys.argv[3] not in {"weighted_sum", "worst_case"}:
    raise SystemExit(
        "usage: check_heat_load_cases.py SINGLE_PREFIX MULTI_SERIAL_PREFIX "
        "AGGREGATION [MULTI_CUDA_PREFIX]"
    )


def load_run(prefix):
    prefix = Path(prefix)
    summary = json.loads(Path(str(prefix) + ".optimization.json").read_text())
    with Path(str(prefix) + ".csv").open(newline="") as stream:
        history = list(csv.DictReader(stream))
    tree = ET.parse(Path(str(prefix) + ".vtu"))
    density = None
    for array in tree.iter("DataArray"):
        if array.attrib.get("Name") != "density":
            continue
        value = (array.text or "").strip()
        if array.attrib.get("format") == "ascii":
            density = [float(item) for item in value.split()]
            break
        header_end = value.find("==")
        if header_end < 0:
            raise SystemExit(f"{prefix}: invalid binary density header")
        header = base64.b64decode(value[:header_end + 2])
        blocks, block_size, last_size, *compressed_sizes = struct.unpack(
            "<" + "I" * (len(header) // 4), header
        )
        payload = base64.b64decode(value[header_end + 2:])
        if blocks != 1 or len(compressed_sizes) != 1:
            raise SystemExit(f"{prefix}: unexpected compressed density blocks")
        raw = zlib.decompress(payload)
        expected = block_size * (blocks - 1) + last_size
        if len(raw) != expected or len(raw) % 4:
            raise SystemExit(f"{prefix}: invalid decompressed density size")
        density = list(struct.unpack("<" + "f" * (len(raw) // 4), raw))
        break
    if density is None:
        raise SystemExit(f"{prefix}: missing density array")
    return summary, history, density


single, single_history, single_density = load_run(sys.argv[1])
serial, serial_history, serial_density = load_run(sys.argv[2])
aggregation = sys.argv[3]
if serial.get("load_case_aggregation") != aggregation:
    raise SystemExit("heat summary does not identify the requested aggregation")
resolved = json.loads(Path(str(sys.argv[2]) + ".resolved.json").read_text())
resolved_cases = resolved["load"]["cases"]
if aggregation == "worst_case" and not (
        any("sink_patch" in item for item in resolved_cases) and
        any("sink_patch" not in item for item in resolved_cases)):
    raise SystemExit(
        "worst-case heat test must exercise both a per-case sink and shared-sink fallback"
    )
responses = serial.get("load_case_responses", [])
if len(responses) != 2 or len({item["name"] for item in responses}) != 2:
    raise SystemExit("heat multi-case run must report two uniquely named cases")
if not math.isclose(sum(item["weight"] for item in responses), 1.0,
                    rel_tol=0.0, abs_tol=1e-12):
    raise SystemExit("heat case weights do not sum to one")
for summary, key in ((serial, "initial_objective"), (serial, "final_objective")):
    field = "initial_response" if key == "initial_objective" else "final_response"
    aggregate = (sum(item["weight"] * item[field] for item in responses)
                 if aggregation == "weighted_sum"
                 else max(item[field] for item in responses))
    if not math.isclose(aggregate, summary[key], rel_tol=1e-9, abs_tol=1e-10):
        raise SystemExit(f"reported {aggregation} heat response does not match {key}")
if (not math.isclose(float(serial_history[0]["objective"]), serial["initial_objective"],
                     rel_tol=1e-10, abs_tol=1e-10) or
        not math.isclose(float(serial_history[-1]["objective"]), serial["final_objective"],
                         rel_tol=1e-10, abs_tol=1e-10)):
    raise SystemExit("heat history does not match optimization summary")
if len(single_density) != len(serial_density):
    raise SystemExit("single and multi-case density fields have different sizes")
if max(abs(a - b) for a, b in zip(single_density, serial_density)) <= 1e-3:
    raise SystemExit("adding a second heat source case did not change the design")
if len(sys.argv) == 5:
    cuda, cuda_history, cuda_density = load_run(sys.argv[4])
    if cuda.get("load_case_aggregation") != aggregation:
        raise SystemExit("CUDA heat summary does not identify the requested aggregation")
    cuda_resolved = json.loads(Path(str(sys.argv[4]) + ".resolved.json").read_text())
    if cuda_resolved["load"]["cases"] != resolved_cases:
        raise SystemExit("CPU/CUDA resolved heat load cases differ")
    if len(serial_density) != len(cuda_density) or max(
            abs(a - b) for a, b in zip(serial_density, cuda_density)) > 2e-6:
        raise SystemExit("CPU/CUDA heat multi-case density parity failed")
    if len(serial_history) != len(cuda_history) or max(
            abs(float(a["objective"]) - float(b["objective"]))
            for a, b in zip(serial_history, cuda_history)) > 1e-8:
        raise SystemExit("CPU/CUDA heat multi-case objective parity failed")
print(f"{aggregation} heat-source responses, design change, and CPU/CUDA parity validated")

#!/usr/bin/env python3
"""Validate weighted two-load optimization, per-load reports, and backend parity."""
import csv
import base64
import json
import math
from pathlib import Path
import struct
import sys
import zlib
import xml.etree.ElementTree as ET


if len(sys.argv) not in {3, 4}:
    raise SystemExit(
        "usage: check_multi_load_outputs.py SINGLE_PREFIX MULTI_SERIAL_PREFIX [MULTI_CUDA_PREFIX]"
    )
single_prefix, serial_prefix = map(Path, sys.argv[1:3])
cuda_prefix = Path(sys.argv[3]) if len(sys.argv) == 4 else None


def load_run(prefix):
    summary = json.loads(Path(str(prefix) + ".optimization.json").read_text())
    with Path(str(prefix) + ".csv").open(newline="") as stream:
        history = list(csv.DictReader(stream))
    tree = ET.parse(Path(str(prefix) + ".vtu"))
    density = None
    for array in tree.iter("DataArray"):
        if array.attrib.get("Name") == "density":
            text = (array.text or "").strip()
            if array.attrib.get("format") == "ascii":
                density = [float(value) for value in text.split()]
            else:
                header_end = text.find("==")
                if header_end < 0:
                    raise SystemExit(f"{prefix}: invalid binary density header")
                header = base64.b64decode(text[:header_end + 2])
                if len(header) < 16:
                    raise SystemExit(f"{prefix}: truncated binary density header")
                blocks, block_size, last_size, *compressed_sizes = struct.unpack(
                    "<" + "I" * (len(header) // 4), header
                )
                payload = base64.b64decode(text[header_end + 2:])
                if blocks != 1 or len(compressed_sizes) != 1:
                    raise SystemExit(f"{prefix}: unexpected compressed density blocks")
                decompressed = zlib.decompress(payload)
                expected_size = block_size * (blocks - 1) + last_size
                if len(decompressed) != expected_size or \
                        len(decompressed) % struct.calcsize("<f"):
                    raise SystemExit(f"{prefix}: invalid decompressed density size")
                density = list(struct.unpack(
                    "<" + "f" * (len(decompressed) // struct.calcsize("<f")),
                    decompressed,
                ))
            break
    if density is None:
        raise SystemExit(f"{prefix}: density field is missing")
    return summary, history, density


single, single_history, single_density = load_run(single_prefix)
serial, serial_history, serial_density = load_run(serial_prefix)
responses = serial.get("load_case_responses", [])
if [item["name"] for item in responses] != ["upper-edge", "lower-edge"]:
    raise SystemExit("two-load optimization did not report both named load cases")
if not math.isclose(sum(item["weight"] for item in responses), 1.0,
                    rel_tol=0.0, abs_tol=1e-12):
    raise SystemExit("two-load weights do not sum to one")
for field in ("initial_compliance", "final_compliance"):
    aggregate = sum(item["weight"] * item[field] for item in responses)
    if not math.isclose(aggregate, serial[
            "initial_objective" if field == "initial_compliance" else
            "final_objective"], rel_tol=1e-9, abs_tol=1e-10):
        raise SystemExit(f"reported weighted {field} does not match the aggregate")
if not math.isclose(float(serial_history[0]["compliance"]),
                    serial["initial_objective"], rel_tol=1e-10) or \
        not math.isclose(float(serial_history[-1]["compliance"]),
                         serial["final_objective"], rel_tol=1e-10):
    raise SystemExit("two-load objective history does not match its summary")
if len(single_density) != len(serial_density):
    raise SystemExit("single and multi-load density fields have different sizes")
design_change = max(abs(a - b) for a, b in zip(single_density, serial_density))
if design_change <= 1e-3:
    raise SystemExit("adding the second load did not measurably change the design")
if cuda_prefix:
    cuda, cuda_history, cuda_density = load_run(cuda_prefix)
    if len(serial_density) != len(cuda_density):
        raise SystemExit("CPU/CUDA two-load density fields have different sizes")
    backend_difference = max(abs(a - b) for a, b in zip(serial_density, cuda_density))
    if backend_difference > 2e-6:
        raise SystemExit("CPU and CUDA two-load density fields exceed parity tolerance")
    if len(cuda_history) != len(serial_history):
        raise SystemExit("CPU/CUDA two-load histories have different lengths")
    history_difference = max(
        abs(float(a["compliance"]) - float(b["compliance"]))
        for a, b in zip(serial_history, cuda_history)
    )
    if history_difference > 1e-8:
        raise SystemExit("CPU/CUDA two-load objective histories exceed parity tolerance")
print("weighted load responses, design change, and CPU/CUDA parity validated")

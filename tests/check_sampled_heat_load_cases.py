#!/usr/bin/env python3
"""Check sampled per-load heat sources and optional CPU/CUDA parity."""
import base64
import csv
import json
import math
from pathlib import Path
import struct
import sys
import xml.etree.ElementTree as ET
import zlib

if len(sys.argv) not in {3, 4}:
    raise SystemExit(
        "usage: check_sampled_heat_load_cases.py CASE_FILE SERIAL_PREFIX [CUDA_PREFIX]"
    )
case_path = Path(sys.argv[1])
serial_prefix = Path(sys.argv[2])
cuda_prefix = Path(sys.argv[3]) if len(sys.argv) == 4 else None
case = json.loads(case_path.read_text(encoding="utf-8"))
expected_cases = case["load"]["cases"]


def load_run(prefix):
    prefix = Path(prefix)
    summary = json.loads(Path(str(prefix) + ".optimization.json").read_text())
    resolved = json.loads(Path(str(prefix) + ".resolved.json").read_text())
    with Path(str(prefix) + ".csv").open(newline="") as stream:
        history = list(csv.DictReader(stream))
    density = None
    for array in ET.parse(Path(str(prefix) + ".vtu")).iter("DataArray"):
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
        raw = zlib.decompress(base64.b64decode(value[header_end + 2:]))
        expected_size = block_size * (blocks - 1) + last_size
        if blocks != 1 or len(compressed_sizes) != 1 or len(raw) != expected_size or len(raw) % 4:
            raise SystemExit(f"{prefix}: invalid compressed density array")
        density = list(struct.unpack("<" + "f" * (len(raw) // 4), raw))
        break
    if density is None:
        raise SystemExit(f"{prefix}: missing density array")

    if summary.get("load_case_aggregation") != "weighted_sum":
        raise SystemExit(f"{prefix}: expected weighted-sum load aggregation")
    resolved_cases = resolved["load"]["cases"]
    if len(resolved_cases) != len(expected_cases):
        raise SystemExit(f"{prefix}: resolved load-case count differs from input")
    responses = summary.get("load_case_responses", [])
    if [item["name"] for item in responses] != [item["name"] for item in expected_cases]:
        raise SystemExit(f"{prefix}: reported load-case names/order differ from input")
    source_payloads = []
    for original, saved in zip(expected_cases, resolved_cases):
        if saved["name"] != original["name"] or saved.get("sampled_source") != (
                prefix.parent / f"{case['name']}.{original['name']}.sampled-source.csv").name:
            raise SystemExit(f"{prefix}: sampled CSV is not associated with {original['name']}")
        source = (case_path.parent / original["sampled_source"]).read_bytes()
        archived = (prefix.parent / saved["sampled_source"]).read_bytes()
        if archived != source:
            raise SystemExit(f"{prefix}: archived CSV differs for {original['name']}")
        source_payloads.append(source)
    if len(set(source_payloads)) != len(source_payloads):
        raise SystemExit(f"{prefix}: load cases do not have distinct sampled grids")

    weights = [item["weight"] for item in responses]
    if not math.isclose(sum(weights), 1.0, rel_tol=0.0, abs_tol=1e-12):
        raise SystemExit(f"{prefix}: load-case weights do not sum to one")
    for key, response_key in (("initial_objective", "initial_response"),
                              ("final_objective", "final_response")):
        aggregate = sum(item["weight"] * item[response_key] for item in responses)
        if not math.isclose(aggregate, summary[key], rel_tol=1e-9, abs_tol=1e-10):
            raise SystemExit(f"{prefix}: weighted responses do not match {key}")
    if len(responses) > 1 and len({item["final_response"] for item in responses}) == 1:
        raise SystemExit(f"{prefix}: sampled load grids produced identical load responses")
    if len(history) < 2:
        raise SystemExit(f"{prefix}: expected initial and updated objective history")
    for history_row, key in ((history[0], "initial_objective"),
                             (history[-1], "final_objective")):
        if not math.isclose(float(history_row["objective"]), summary[key],
                            rel_tol=1e-10, abs_tol=1e-10):
            raise SystemExit(f"{prefix}: objective history does not match {key}")
    return summary, history, density, responses, resolved_cases


serial, serial_history, serial_density, serial_responses, serial_cases = load_run(serial_prefix)
if cuda_prefix is not None:
    cuda, cuda_history, cuda_density, cuda_responses, cuda_cases = load_run(cuda_prefix)
    if serial_cases != cuda_cases:
        raise SystemExit("CPU/CUDA resolved sampled heat load cases differ")
    if len(serial_history) != len(cuda_history):
        raise SystemExit("CPU/CUDA sampled heat histories have different lengths")
    history_difference = max(
        abs(float(left["objective"]) - float(right["objective"]))
        for left, right in zip(serial_history, cuda_history)
    )
    if history_difference > 1e-8:
        raise SystemExit("CPU/CUDA sampled heat objective parity failed")
    response_difference = max(
        abs(left["final_response"] - right["final_response"])
        for left, right in zip(serial_responses, cuda_responses)
    )
    if response_difference > 1e-8:
        raise SystemExit("CPU/CUDA per-load sampled heat response parity failed")
    if len(serial_density) != len(cuda_density) or max(
            abs(left - right) for left, right in zip(serial_density, cuda_density)) > 2e-6:
        raise SystemExit("CPU/CUDA sampled heat density parity failed")
print("per-load sampled heat sources, aggregation, and optional CPU/CUDA parity validated")

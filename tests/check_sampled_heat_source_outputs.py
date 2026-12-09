#!/usr/bin/env python3
"""Verify the sampled heat input is archived and used in an optimization run."""

import csv
import json
import math
from pathlib import Path
import sys


if len(sys.argv) != 3:
    raise SystemExit(
        "usage: check_sampled_heat_source_outputs.py SAMPLED_PREFIX BASELINE_PREFIX"
    )

prefix = Path(sys.argv[1])
baseline_prefix = Path(sys.argv[2])
resolved = json.loads(Path(str(prefix) + ".resolved.json").read_text())
summary = json.loads(Path(str(prefix) + ".optimization.json").read_text())
baseline_resolved = json.loads(
    Path(str(baseline_prefix) + ".resolved.json").read_text()
)
baseline_summary = json.loads(
    Path(str(baseline_prefix) + ".optimization.json").read_text()
)
history_path = Path(str(prefix) + ".csv")
history = list(csv.DictReader(history_path.open(newline="", encoding="utf-8")))

relative_source = resolved["load"]["sampled_source"]
if Path(relative_source).is_absolute() or Path(relative_source).name != relative_source:
    raise SystemExit("resolved sampled source must be archived beside the resolved case")
source_path = prefix.parent / relative_source
if not source_path.is_file():
    raise SystemExit("resolved sampled source CSV was not copied into the run directory")
with source_path.open(newline="", encoding="utf-8") as source_file:
    rows = list(csv.reader(source_file))
if len(rows) < 2 or len(rows[0]) < 2 or any(len(row) != len(rows[0]) for row in rows):
    raise SystemExit("archived sampled source is not a rectangular grid of at least 2×2")
if any(not math.isfinite(float(value)) or float(value) < 0.0
       for row in rows for value in row):
    raise SystemExit("archived sampled source contains invalid values")

if len(history) != summary["iterations"] + 1 or summary["iterations"] != 3:
    raise SystemExit("sampled-source case did not complete its three-update budget")
if not all(math.isfinite(float(row["objective"])) for row in history):
    raise SystemExit("sampled-source objective history contains non-finite values")
if float(history[-1]["objective"]) >= float(history[0]["objective"]):
    raise SystemExit("sampled-source optimization did not lower the objective")
if abs(float(summary["volume_fraction"]) - 0.4) > 1e-3:
    raise SystemExit("sampled-source run missed its volume target")
if baseline_resolved["load"].get("sampled_source") is not None:
    raise SystemExit("baseline case unexpectedly uses a sampled source")
if math.isclose(
    float(summary["final_objective"]),
    float(baseline_summary["final_objective"]),
    rel_tol=1e-6,
    abs_tol=1e-10,
):
    raise SystemExit("sampled-source field did not change the final objective")

print(
    f"validated {len(rows)}×{len(rows[0])} sampled heat field, "
    f"{summary['iterations']} updates, and objective {summary['final_objective']:.8g} "
    f"(no-sampled-source baseline {baseline_summary['final_objective']:.8g})"
)

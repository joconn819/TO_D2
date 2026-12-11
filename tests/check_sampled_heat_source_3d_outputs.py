#!/usr/bin/env python3
"""Check the sampled 3D heat run, its archived source, and its baseline."""

import csv
import json
import math
from pathlib import Path
import sys


if len(sys.argv) != 3:
    raise SystemExit(
        "usage: check_sampled_heat_source_3d_outputs.py SAMPLED_PREFIX BASELINE_PREFIX"
    )

sampled_prefix = Path(sys.argv[1])
baseline_prefix = Path(sys.argv[2])
resolved = json.loads(Path(str(sampled_prefix) + ".resolved.json").read_text())
summary = json.loads(Path(str(sampled_prefix) + ".optimization.json").read_text())
baseline_resolved = json.loads(
    Path(str(baseline_prefix) + ".resolved.json").read_text()
)
baseline_summary = json.loads(
    Path(str(baseline_prefix) + ".optimization.json").read_text()
)
history = list(csv.DictReader(
    Path(str(sampled_prefix) + ".csv").open(newline="", encoding="utf-8")
))
baseline_history = list(csv.DictReader(
    Path(str(baseline_prefix) + ".csv").open(newline="", encoding="utf-8")
))

relative_source = resolved["load"]["sampled_source"]
if Path(relative_source).is_absolute() or Path(relative_source).name != relative_source:
    raise SystemExit("resolved sampled source must be archived beside the run")
source_path = sampled_prefix.parent / relative_source
if not source_path.is_file():
    raise SystemExit("sampled source CSV was not copied into the run directory")
with source_path.open(newline="", encoding="utf-8") as source_file:
    rows = list(csv.reader(source_file))
layers = []
current = []
for row in rows:
    if not row:
        if not current:
            raise SystemExit("sampled source contains an empty z layer")
        layers.append(current)
        current = []
    else:
        current.append(row)
if current:
    layers.append(current)
if (len(layers) < 2 or len({len(layer) for layer in layers}) != 1 or
    any(len(layer) < 2 for layer in layers) or
    len({len(row) for layer in layers for row in layer}) != 1 or
    not layers[0][0] or len(layers[0][0]) < 2 or
    len(layers) * len(layers[0]) * len(layers[0][0]) > 4096):
    raise SystemExit("sampled source is not a bounded rectangular 3D grid")
if any(not math.isfinite(float(value)) or float(value) < 0.0
       for layer in layers for row in layer for value in row):
    raise SystemExit("sampled source contains invalid values")

if (summary["iterations"] != 1 or len(history) != 2 or
    baseline_summary["iterations"] != 1 or len(baseline_history) != 2):
    raise SystemExit("sampled-source integration cases must each complete one update")
if baseline_resolved["load"].get("sampled_source") is not None:
    raise SystemExit("baseline case unexpectedly uses a sampled source")
objectives = [float(row["objective"]) for row in history]
baseline_objectives = [float(row["objective"]) for row in baseline_history]
if not all(math.isfinite(value) for value in objectives + baseline_objectives):
    raise SystemExit("sampled-source case produced a non-finite objective")
if (abs(objectives[0] - baseline_objectives[0]) < 1e-3 or
    math.isclose(objectives[-1], baseline_objectives[-1],
                 rel_tol=1e-6, abs_tol=1e-10)):
    raise SystemExit("sampled source did not change the objective from the control")
if (abs(float(summary["volume_fraction"]) - 0.5) > 1e-3 or
    abs(float(baseline_summary["volume_fraction"]) - 0.5) > 1e-3):
    raise SystemExit("sampled-source integration case missed its volume target")

print(
    f"validated {len(layers[0][0])}×{len(layers[0])}×{len(layers)} sampled source, "
    f"objective {objectives[0]:.8g}→{objectives[-1]:.8g} "
    f"(no-sample control {baseline_objectives[0]:.8g}→{baseline_objectives[-1]:.8g})"
)

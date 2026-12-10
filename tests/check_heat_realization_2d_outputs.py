#!/usr/bin/env python3
"""Check generated 2D heat realization and independent solid reanalysis."""
import json
from pathlib import Path
import sys


if len(sys.argv) != 2:
    raise SystemExit("usage: check_heat_realization_2d_outputs.py OUTPUT_PREFIX")
prefix = Path(sys.argv[1])
profile_path = Path(str(prefix) + ".profile.json")
realization_path = Path(str(prefix) + ".realization.json")
stl_path = Path(str(prefix) + ".stl")
reanalysis_path = Path(str(prefix) + ".reanalysis.json")
for path in (profile_path, realization_path, stl_path, reanalysis_path):
    if not path.is_file():
        raise SystemExit(f"missing 2D heat realization artifact: {path}")
profile = json.loads(profile_path.read_text())
record = json.loads(realization_path.read_text())
analysis = json.loads(reanalysis_path.read_text())
if profile.get("format") != "TO_D2_PLANAR_PROFILE":
    raise SystemExit("2D heat profile has an unsupported format")
if record.get("format") != "TO_D2_HEAT_REALIZATION_2D":
    raise SystemExit("2D heat realization record has an unsupported format")
nx, ny = profile["mesh_dimensions"]
mask = profile["mask"]
if len(mask) != ny or any(len(row) != nx for row in mask):
    raise SystemExit("2D heat profile mask dimensions are inconsistent")
retained = sum(sum(row) for row in mask)
if retained != record["geometry"]["retained_cell_count"]:
    raise SystemExit("2D heat realization retained cell count is inconsistent")
attachments = profile["attachments"]
if (len(attachments) != 1 or attachments[0]["kind"] != "sink" or
        attachments[0]["side"] != "left"):
    raise SystemExit("2D heat profile must preserve one left-edge sink")
for x, y in attachments[0]["cells"]:
    if x != 0 or not 0 <= y < ny or not mask[y][x]:
        raise SystemExit("2D heat profile sink cells are not retained")
if analysis.get("analysis") != "solid_only_heat_2d":
    raise SystemExit("2D heat reanalysis did not use the solid-only model")
if analysis.get("retained_cells") != retained:
    raise SystemExit("2D heat reanalysis retained cell count differs")
if (analysis.get("dofs", 0) <= 0 or analysis.get("thermal_compliance", -1) <= 0 or
        analysis.get("maximum_temperature", -1) <= 0):
    raise SystemExit("2D heat reanalysis returned invalid responses")
if analysis.get("relative_free_residual", 1) > 1e-8:
    raise SystemExit("2D heat reanalysis residual is too large")
if analysis.get("relative_heat_imbalance", 1) > 1e-8:
    raise SystemExit("2D heat reanalysis source/sink balance is too large")
sink_rates = analysis.get("sink_heat_rates", [])
if (len(sink_rates) != 1 or sink_rates[0] <= 0 or
        abs(sink_rates[0] - analysis.get("sink_heat_rate", 0.0)) > 1e-10):
    raise SystemExit("2D heat reanalysis per-sink rate is missing or inconsistent")
print("2D heat realization artifacts and independent reanalysis validated")

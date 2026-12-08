#!/usr/bin/env python3
"""Verify localized heat sink selection survives optimization and realization."""
import json
from pathlib import Path
import sys


if len(sys.argv) != 3 or sys.argv[1] not in {"2", "3"}:
    raise SystemExit("usage: check_heat_sink_outputs.py DIMENSION OUTPUT_PREFIX")
dimension = int(sys.argv[1])
prefix = Path(sys.argv[2])
resolved = json.loads(Path(str(prefix) + ".resolved.json").read_text())
analysis = json.loads(Path(str(prefix) + ".reanalysis.json").read_text())

if dimension == 2:
    profile = json.loads(Path(str(prefix) + ".profile.json").read_text())
    nx, ny = profile["mesh_dimensions"]
    sink = resolved["load"]["sink"]
    selected_rows = [
        row for row in range(ny)
        if sink["center_y"] - 0.5 * sink["width_y"] <= (row + 0.5) / ny <=
        sink["center_y"] + 0.5 * sink["width_y"]
    ]
    if not selected_rows:
        selected_rows = [min(ny - 1, int(sink["center_y"] * ny))]
    attachments = profile["attachments"]
    expected_cells = {(0, row) for row in selected_rows}
    actual_cells = {tuple(cell) for cell in attachments[0]["cells"]}
    mask = profile["mask"]
    retained = sum(sum(row) for row in mask)
    expected_analysis = "solid_only_heat_2d"
elif dimension == 3:
    record = json.loads(Path(str(prefix) + ".realization.json").read_text())
    nx, ny, nz = record["mesh"]["dimensions"]
    ranges = resolved["load"]["sink_patch_3d"]["ranges"]
    selected_y = [i for i in range(ny)
                  if ranges["y"][0] <= (i + 0.5) / ny <= ranges["y"][1]]
    selected_z = [i for i in range(nz)
                  if ranges["z"][0] <= (i + 0.5) / nz <= ranges["z"][1]]
    if not selected_y:
        selected_y = [min(ny - 1, int(0.5 * sum(ranges["y"]) * ny))]
    if not selected_z:
        selected_z = [min(nz - 1, int(0.5 * sum(ranges["z"]) * nz))]
    attachments = record["attachments"]
    expected_cells = {(0, y, z) for z in selected_z for y in selected_y}
    actual_cells = {tuple(cell) for cell in attachments[0]["cells"]}
    retained = record["geometry"]["retained_voxel_count"]
    expected_analysis = "solid_only_heat_3d"

if len(attachments) != 1 or attachments[0]["kind"] != "sink":
    raise SystemExit("localized sink attachment is missing or on the wrong boundary")
if dimension == 2 and attachments[0].get("side") != "left":
    raise SystemExit("2D localized sink attachment is not on the left edge")
if dimension == 3 and attachments[0].get("face") != "x_min":
    raise SystemExit("3D localized sink attachment is not on x_min")
if actual_cells != expected_cells:
    raise SystemExit(
        f"sink attachment cells differ from configured patch: {actual_cells} != {expected_cells}"
    )
if dimension == 2:
    if any(not mask[y][0] for _, y in expected_cells):
        raise SystemExit("2D realization did not retain every selected sink cell")
else:
    mask_path = Path(str(prefix) + ".realization.json")
    mask_metadata = record["mask_artifact"]
    mask = (mask_path.parent / mask_metadata["file"]).read_bytes()
    if any(mask[(z * ny + y) * nx] != 1 for _, y, z in expected_cells):
        raise SystemExit("3D realization did not retain every selected sink cell")

if analysis.get("analysis") != expected_analysis:
    raise SystemExit("localized sink case did not run independent solid reanalysis")
if analysis.get("retained_cells", analysis.get("retained_voxels")) != retained:
    raise SystemExit("localized sink reanalysis retained-cell count differs")
if analysis.get("relative_free_residual", 1) > 1e-8:
    raise SystemExit("localized sink reanalysis residual is too large")
if analysis.get("relative_heat_imbalance", 1) > 1e-8:
    raise SystemExit("localized sink source/sink balance is too large")
print(f"{dimension}D localized sink realization and heat balance validated")

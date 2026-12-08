#!/usr/bin/env python3
"""Verify source-region heat cases retain their localized source in solid reanalysis."""
import json
from pathlib import Path
import sys

if len(sys.argv) != 3 or sys.argv[1] not in {"2", "3"}:
    raise SystemExit("usage: check_heat_source_region_outputs.py DIMENSION OUTPUT_PREFIX")
dimension = int(sys.argv[1])
prefix = Path(sys.argv[2])
resolved = json.loads(Path(str(prefix) + ".resolved.json").read_text())
analysis = json.loads(Path(str(prefix) + ".reanalysis.json").read_text())
regions = resolved["load"]["source_regions"]
if not regions:
    raise SystemExit("resolved source-region case contains no regions")
if dimension == 2:
    profile = json.loads(Path(str(prefix) + ".profile.json").read_text())
    nx, ny = profile["mesh_dimensions"]
    retained = sum(sum(row) for row in profile["mask"])
    if analysis["analysis"] != "solid_only_heat_2d":
        raise SystemExit("2D source-region case did not run solid-only heat reanalysis")
else:
    record = json.loads(Path(str(prefix) + ".realization.json").read_text())
    nx, ny, nz = record["mesh"]["dimensions"]
    retained = record["geometry"]["retained_voxel_count"]
    if analysis["analysis"] != "solid_only_heat_3d":
        raise SystemExit("3D source-region case did not run solid-only heat reanalysis")
if analysis.get("retained_cells", analysis.get("retained_voxels")) != retained:
    raise SystemExit("source-region reanalysis retained-cell count is inconsistent")
background_heat = resolved["load"]["heat_source"] * retained / (nx * ny * (nz if dimension == 3 else 1))
if analysis["generated_heat"] <= background_heat + 1e-9:
    raise SystemExit("localized source did not add heat on retained cells")
if analysis["relative_heat_imbalance"] > 1e-8:
    raise SystemExit("localized-source solid reanalysis heat balance is too large")
if analysis["relative_free_residual"] > 1e-8:
    raise SystemExit("localized-source solid reanalysis residual is too large")
print(f"{dimension}D localized source and solid heat balance validated")

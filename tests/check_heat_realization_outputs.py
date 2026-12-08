#!/usr/bin/env python3
"""Validate the 3D heat voxel export and independent solid solve outputs."""
import json
import math
import sys
from pathlib import Path

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "realization"))
from voxel_realization import read_voxel_realization_record  # noqa: E402

prefix = Path(sys.argv[1])
record_path = Path(str(prefix) + ".realization.json")
record = read_voxel_realization_record(record_path)
mask_path = record_path.parent / record["mask_artifact"]["file"]
mask = mask_path.read_bytes()
reanalysis = json.loads(Path(str(prefix) + ".reanalysis.json").read_text())
assert record["mesh"]["dimensions"] == [12, 12, 12]
assert record["geometry"]["retained_voxel_count"] == sum(value != 0 for value in mask)
assert record["validation"]["watertight"]
assert record["validation"]["consistently_oriented"]
assert record["validation"]["vertex_manifold"]
assert any(item["kind"] == "sink" and item["face"] == "x_min"
           for item in record["attachments"])
assert Path(str(prefix) + ".stl").is_file()
assert reanalysis["analysis"] == "solid_only_heat_3d"
assert reanalysis["retained_voxels"] == sum(value != 0 for value in mask)
assert reanalysis["dofs"] > 0
assert reanalysis["thermal_compliance"] > 0.0
assert reanalysis["maximum_temperature"] > 0.0
assert math.isclose(reanalysis["generated_heat"], reanalysis["sink_heat_rate"],
                    rel_tol=1e-8, abs_tol=1e-10)
assert reanalysis["relative_free_residual"] <= 1e-8
assert reanalysis["relative_heat_imbalance"] <= 1e-8
print("3D heat realization artifacts and independent reanalysis validated")

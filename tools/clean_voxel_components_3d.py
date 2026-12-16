#!/usr/bin/env python3
"""Remove unanchored face components from a thresholded 3D density field.

The cleaned mask is exported through the standard voxel realization path.
An audit records the input hash and the number of cells removed.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from boundary_attachments_3d import BoundaryAttachment3D, add_voxel_boundary_attachments
from density_grid_3d import DensityGrid3D, read_vtu_density_3d
from voxel_realization import realize_vtu_to_voxel_solid


def clean(grid, threshold, attachments):
    if not attachments:
        raise ValueError("at least one attachment is required")
    if not 0 <= threshold <= 1:
        raise ValueError("threshold must lie in [0, 1]")
    mask = tuple(tuple(tuple(int(v >= threshold) for v in row) for row in plane)
                 for plane in grid.density)
    attached = add_voxel_boundary_attachments(grid, mask, attachments)
    remaining = {(x, y, z) for z, plane in enumerate(attached.mask)
                 for y, row in enumerate(plane) for x, value in enumerate(row) if value}
    original_count = len(remaining)
    components = []
    while remaining:
        seed = remaining.pop()
        component = {seed}
        stack = [seed]
        while stack:
            x, y, z = stack.pop()
            for neighbor in ((x-1, y, z), (x+1, y, z), (x, y-1, z),
                             (x, y+1, z), (x, y, z-1), (x, y, z+1)):
                if neighbor in remaining:
                    remaining.remove(neighbor)
                    component.add(neighbor)
                    stack.append(neighbor)
        components.append(component)
    anchors = {cell for item in attached.attachments for cell in item.cells}
    anchored = [part for part in components if part & anchors]
    if len(anchored) != 1 or not anchors <= anchored[0]:
        raise ValueError("attachment cells do not belong to one face component")
    kept = anchored[0]
    values = tuple(tuple(tuple(float((x, y, z) in kept) for x in range(grid.nx))
                         for y in range(grid.ny)) for z in range(grid.nz))
    cleaned = DensityGrid3D(grid.nx, grid.ny, grid.nz, grid.origin, grid.spacing,
                            grid.dimensions, values)
    return cleaned, {"components_before": len(components), "cells_before": original_count,
                     "cells_after": len(kept), "removed_cells": original_count-len(kept),
                     "attachment_added_cells": attached.added_cells}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("density", type=Path)
    parser.add_argument("case", type=Path)
    parser.add_argument("output_prefix", type=Path)
    parser.add_argument("--threshold", type=float, required=True)
    args = parser.parse_args()
    case = json.loads(args.case.read_text())
    config = case["realization"]
    attachments = tuple(BoundaryAttachment3D(**item) for item in config["attachments"])
    grid = read_vtu_density_3d(args.density)
    cleaned, audit = clean(grid, args.threshold, attachments)
    prefix = args.output_prefix
    prefix.parent.mkdir(parents=True, exist_ok=True)
    audit.update({"schema_version": 1, "input_sha256": hashlib.sha256(
        args.density.read_bytes()).hexdigest(), "input_threshold": args.threshold,
        "operation": "retain component containing all attachment cells"})
    try:
        realize_vtu_to_voxel_solid(
            cleaned, stl_path=str(prefix)+".stl", record_path=str(prefix)+".realization.json",
            mask_path=str(prefix)+".mask.bin", source_run_id=case["name"]+"-component-cleanup",
            units=config["units"], threshold=0.5, attachments=attachments)
        audit["surface_status"] = "valid"
    except ValueError as error:
        audit["surface_status"] = "rejected"
        audit["reason"] = str(error)
        Path(str(prefix)+".cleanup.json").write_text(json.dumps(audit, indent=2)+"\n")
        raise SystemExit(str(error)) from error
    Path(str(prefix)+".cleanup.json").write_text(json.dumps(audit, indent=2)+"\n")


if __name__ == "__main__":
    main()

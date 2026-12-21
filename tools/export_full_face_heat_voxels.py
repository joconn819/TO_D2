#!/usr/bin/env python3
"""Export a 3D heat density VTU with a full x-min sink attachment."""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "realization"))
from boundary_attachments_3d import BoundaryAttachment3D
from voxel_realization import realize_vtu_to_voxel_solid


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("density", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--source-run-id", required=True)
    parser.add_argument("--units", default="m")
    parser.add_argument("--threshold", type=float, default=.5)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    realize_vtu_to_voxel_solid(
        args.density, stl_path=args.output / "solid.stl",
        record_path=args.output / "record.json", mask_path=args.output / "mask.bin",
        source_run_id=args.source_run_id, units=args.units, threshold=args.threshold,
        attachments=(BoundaryAttachment3D(
            "sink", "sink", "x_min", {"y": (0., 1.), "z": (0., 1.)}),),
    )


if __name__ == "__main__":
    main()

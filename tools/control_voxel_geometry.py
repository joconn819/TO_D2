#!/usr/bin/env python3
"""Apply explicit voxel controls to a 3D density VTU and export validated STL."""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "realization"))
from density_grid_3d import read_vtu_density_3d
from extrude import write_ascii_stl
from voxel_controls import apply_controls


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("stl", type=Path)
    p.add_argument("report", type=Path)
    p.add_argument("--threshold", type=float, default=0.5)
    p.add_argument("--smoothing-steps", type=int, default=0)
    p.add_argument("--remove-components-below", type=int, default=0)
    p.add_argument("--fill-holes-at-most", type=int, default=0)
    p.add_argument("--feature-radius", type=float)
    p.add_argument("--protected", type=Path, help="JSON list of occupied [x,y,z] cell indices")
    p.add_argument("--protected-faces", type=Path,
                   help='JSON list of exposed [x,y,z,face] entries, e.g. [[0,1,2,"x_min"]]')
    args = p.parse_args()
    paths = [args.source.resolve(), args.stl.resolve(), args.report.resolve()]
    if len(set(paths)) != 3 or args.stl.exists() or args.report.exists():
        p.error("output paths must be distinct new files")
    grid = read_vtu_density_3d(args.source)
    if grid.nx*grid.ny*grid.nz > 250000:
        p.error("voxel controls are limited to 250000 cells")
    protected = json.loads(args.protected.read_text()) if args.protected else []
    faces = json.loads(args.protected_faces.read_text()) if args.protected_faces else []
    _, surface, report = apply_controls(
        grid, args.threshold, smoothing_steps=args.smoothing_steps,
        remove_below=args.remove_components_below, fill_holes_at_most=args.fill_holes_at_most,
        feature_radius=args.feature_radius, protected=protected, protected_faces=faces)
    report.update(source=str(args.source), threshold=args.threshold)
    write_ascii_stl(surface, args.stl)
    with args.report.open("x") as stream:
        json.dump(report, stream, indent=2)
        stream.write("\n")


if __name__ == "__main__":
    main()

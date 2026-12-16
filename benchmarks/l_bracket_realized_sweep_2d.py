#!/usr/bin/env python3
"""Sweep sharp-solid thresholds on saved true-notch stress designs."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT/"tools"), str(ROOT/"realization")]
from case_config import load_case
from gmsh_density_grid import gmsh_density_grid
from realization_pipeline import realize_gmsh_active_density_to_solid


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=Path, required=True)
    parser.add_argument("--field", type=Path, required=True)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--threshold", type=float, action="append", required=True)
    args = parser.parse_args()
    case = load_case(args.case)
    mesh, material = case["mesh"], case["material"]
    with (args.field/"cell-centers.csv").open() as stream:
        centers = [(float(r["x_center"]), float(r["y_center"])) for r in csv.DictReader(stream)]
    with (args.field/"density.csv").open() as stream:
        densities = [float(r["density"]) for r in csv.DictReader(stream)]
    # Both archived files use deal.II active_cell_index ordering.
    for filename in ("cell-centers.csv", "density.csv"):
        with (args.field/filename).open() as stream:
            if [int(r["active_cell_index"]) for r in csv.DictReader(stream)] != list(range(len(centers))):
                raise ValueError("active cell indices must be contiguous")
    if len(centers) != len(densities):
        raise ValueError("field length mismatch")
    active = gmsh_density_grid(mesh, centers, densities, clamp_group=mesh["clamp_group"],
                               load_group=mesh["load_group"])
    results = []
    with tempfile.TemporaryDirectory() as temporary:
        p = Path(temporary)
        for threshold in args.threshold:
            row = {"threshold": threshold}
            try:
                realized = realize_gmsh_active_density_to_solid(
                    mesh, centers, densities, clamp_group=mesh["clamp_group"],
                    load_group=mesh["load_group"], profile_path=p/"profile.json",
                    stl_path=p/"solid.stl", record_path=p/"record.json",
                    source_run_id=case["name"], units="m", threshold=threshold,
                    thickness=.05)
                mask = p/"mask.csv"
                with mask.open("w", newline="") as stream:
                    writer = csv.writer(stream, lineterminator="\n")
                    writer.writerow(("active_cell_index", "retained"))
                    writer.writerows((i, realized.profile.mask[y][x]) for i, (x, y)
                                     in enumerate(active.active_cell_coordinates))
                command = [str(args.executable.resolve()), "--gmsh-elasticity-solid-reanalysis",
                           str((args.case.resolve().parent/mesh["file"]).resolve()),
                           "--retained-cell-mask-csv", str(mask),
                           "--clamp-boundary-physical-id", str(mesh["gmsh_clamp_boundary_id"]),
                           "--load-boundary-physical-id", str(mesh["gmsh_load_boundary_id"]),
                           "--vertical-resultant", str(case["load"]["vertical_resultant"]),
                           "--young-modulus", str(material["young_modulus"]),
                           "--poisson-ratio", str(material["poisson_ratio"]),
                           "--kinematics", case["discretization"]["kinematics"],
                           "--linear-solver", case["linear_solver"],
                           "--solver-tolerance", "1e-10", "--solver-max-iterations", "4000"]
                completed = subprocess.run(command, capture_output=True, text=True, check=True)
                metrics = json.loads(completed.stdout)
                if (metrics["relative_free_residual"] > 1e-8 or
                        metrics["relative_vertical_force_imbalance"] > 1e-8):
                    raise ValueError("solid equilibrium gate failed")
                row.update(status="realized", area=realized.profile.area, solid=metrics)
            except (ValueError, subprocess.CalledProcessError) as error:
                row.update(status="rejected", reason=(error.stderr.strip()
                           if isinstance(error, subprocess.CalledProcessError) else str(error)))
            results.append(row)
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()

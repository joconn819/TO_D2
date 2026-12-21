#!/usr/bin/env python3
"""Remesh a case-runner bracket and recheck equilibrium on independent P1 meshes."""
import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from l_bracket_realized_3d import evaluate
from remeshed_volume import reanalyze
from voxel_realization import read_voxel_realization_record


def bracket_record(directory):
    solid = json.loads(next(directory.glob("*.solid.json")).read_text())
    record = read_voxel_realization_record(directory / solid["realization_record"])
    anchors = solid["attachment_cells_xyz"]
    shape = record["mesh"]["dimensions"]
    if shape != solid["source_box_shape"] or not math.isclose(
            solid["solid_volume"], record["geometry"]["enclosed_volume"], rel_tol=1e-9):
        raise ValueError("inconsistent bracket source")
    n, _, nz = shape
    cells = np.frombuffer((directory / solid["mask"]).read_bytes(), dtype=np.uint8).reshape(nz, n, n)
    expected = {
        "clamp_y_1": [(i, n-1, k) for i in range(2*n//5) for k in range(nz)],
        "traction_y_0.4": [(i, 2*n//5-1, k) for i in range(19*n//20, n) for k in range(nz)],
    }
    for name, kind in (("clamp_y_1", "support"), ("traction_y_0.4", "load")):
        if sorted(map(tuple, anchors[name])) != expected[name]:
            raise ValueError(f"wrong patch cells for {name}")
        for i, j, k in expected[name]:
            if not cells[k, j, i] or (j+1 < n and cells[k, j+1, i]):
                raise ValueError("attachment does not lie on an exposed positive y face")
        record["attachments"].append(dict(name=name, kind=kind, face="y_max", cells=anchors[name]))
    return record, solid


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path,
                        default=ROOT / "docs/assets/data/bracket-realization-3d-20261221/serial")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    record, solid = bracket_record(args.directory)
    args.output.mkdir(parents=True, exist_ok=True)
    results = []
    for level, limit in enumerate((.00005, .0000125, .000003125)):
        result, (points, cells, state) = reanalyze(
            args.directory / solid["stl"], record, limit, "elasticity", young=1., poisson=.25, force=-1.)
        if not (math.isclose(result["support_area"], .08, rel_tol=1e-8) and
                math.isclose(result["load_area"], .01, rel_tol=1e-8) and
                abs(result["applied_vertical_force"] + 1) < 1e-10 and
                all(result[k] <= 1e-8 for k in ("force_imbalance", "moment_imbalance",
                                                "relative_free_residual"))):
            raise ValueError(f"attachment or equilibrium gate failed: {result}")
        result["relative_compliance_change_from_q1"] = result["compliance"]/solid["compliance"]-1
        np.savez_compressed(args.output/f"mesh-{level}.npz", points=points, cells=cells, state=state)
        results.append(result)
        (args.output/"report.json").write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")
        print(level, result["tetrahedra"], result["compliance"], result["maximum_element_von_mises"],
              flush=True)

    n, _, nz = solid["source_box_shape"]
    density = next(args.directory.glob("*.density.csv"))
    q1 = [evaluate(density, n, nz, solid["threshold"], refinement=level)
          for level in (1, 2, 3)]
    for level, state in enumerate(q1, 1):
        if (state["solid_cells"] != solid["solid_cells"] * level**3 or
                not math.isclose(state["solid_volume"], solid["solid_volume"], rel_tol=1.e-10)):
            raise ValueError("grid refinement changed the solid")
    if not math.isclose(q1[0]["compliance"], solid["compliance"], rel_tol=1.e-8):
        raise ValueError("source Q1 replay mismatch")
    (args.output/"q1.json").write_text(json.dumps(q1, indent=2, allow_nan=False)+"\n")
    print("Q1 compliance", [row["compliance"] for row in q1])


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Compare independent P1 triangles and Q1 subdivisions on one fixed bracket."""

import argparse
import json
from pathlib import Path

import numpy as np

from l_bracket_threshold_limits import ROOT, field_and_anchors, plane_stress
from planar_profile import trace_boundary_loops
from remeshed_elasticity import remesh_elasticity


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    source = ROOT / "docs/assets/data/bracket-threshold-limits-20261221/limits.json"
    chosen = json.loads(source.read_text())["normalized-2d-40"]
    path = ROOT / chosen["field"]
    values, anchors = field_and_anchors(path, 40, 0)
    mask = (values >= chosen["threshold"]) | anchors
    if mask.sum() != chosen["retained_cells"]:
        raise ValueError("source mask mismatch")
    profile = {"loops": [
        dict(points=[[x/40, y/40] for x, y in loop.points], is_hole=loop.is_hole)
        for loop in trace_boundary_loops(mask.T.tolist())]}
    area = float(mask.sum()/1600)
    case = json.loads((path.parent / "case.json").read_text())
    density = json.loads((path.parent / "optimization.json").read_text())
    spec = case["constraints"][0]
    gmsh = ROOT / "cases" / case["mesh"]["file"]
    args.output.mkdir(parents=True, exist_ok=False)
    (args.output / "profile.json").write_text(json.dumps(profile, indent=2)+"\n")
    report = dict(field=chosen["field"], threshold=chosen["threshold"], area=area,
                  active_fraction=area/.64, retained_cells=int(mask.sum()),
                  upper_bound=spec["upper_bound"], density={k: density[k] for k in
                  ("final_active_volume_fraction", "final_compliance",
                   "final_ks_von_mises_stress", "stop_reason")}, q1=[], p1=[])

    def region(x, y):
        return ((y < .9) & (np.hypot(x-.4, y-.4) >= .1) &
                (np.hypot(x-.975, y-.4) >= .1))

    for factor in (1, 2, 4, 8):
        n = factor * 40
        grid = mask.repeat(factor, axis=0).repeat(factor, axis=1)
        q1 = plane_stress(n, grid, spec)
        q1.update(cells=int(grid.sum()), subdivisions=factor)
        if factor == 1 and abs(q1["compliance"]/chosen["native"]["solid"]["compliance"]-1) > 1e-7:
            raise ValueError("coarse Q1 failed the native cross-check")
        report["q1"].append(q1)
        p1, (xy, triangles, u) = remesh_elasticity(
            profile, {"geometry": {"area": area}}, gmsh, .5/n**2,
            young=case["material"]["young_modulus"], poisson=case["material"]["poisson_ratio"],
            force=case["load"]["vertical_resultant"], stress_region=region,
            ks_parameter=spec["ks_parameter"])
        for key in ("relative_free_residual", "relative_vertical_force_imbalance",
                    "relative_horizontal_force_imbalance", "relative_moment_imbalance"):
            if not p1[key] <= 1e-8:
                raise ValueError(f"P1 equilibrium failed for {key}")
        if abs(p1["applied_moment"]+.975) > 1e-10:
            raise ValueError("incorrect load location")
        np.savez_compressed(args.output / f"triangles-{factor}.npz",
                            points=xy, triangles=triangles, displacement=u)
        report["p1"].append(p1)
        print(n, q1["compliance"], p1["compliance"], q1["regional_response"]["value"],
              p1["regional_response"]["value"], flush=True)
    (args.output / "report.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Compare two topology-preserving volume trims on a fixed prismatic bracket."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import distance_transform_edt

from l_bracket_realized_3d import retained_mask, evaluate_mask
from l_bracket_threshold_limits import ROOT, field_and_anchors
from planar_profile import trace_boundary_loops
from voxel_controls import measure


def trim(mask, anchors, limit, score):
    """Remove the lowest-scored admissible through-column, with (x,y) tie breaks."""
    if (mask.shape != anchors.shape or mask.ndim != 3 or mask.dtype != bool or
            anchors.dtype != bool or np.any(anchors & ~mask) or not anchors.any() or
            not (mask == mask[:, :, :1]).all() or limit < anchors.sum()):
        raise ValueError("expected an anchored prismatic mask and feasible anchor budget")
    current = mask.copy()
    fixed = anchors.any(axis=2)
    loops = len(trace_boundary_loops(current[:, :, 0].T.tolist()))
    steps = []
    while current.sum() > limit:
        rank = np.asarray(score(current))
        if rank.shape != fixed.shape or not np.isfinite(rank[current[:, :, 0]]).all():
            raise ValueError("invalid removal scores")
        candidates = sorted((float(rank[i, j]), int(i), int(j))
                            for i, j in np.argwhere(current[:, :, 0] & ~fixed))
        for rejected, (value, i, j) in enumerate(candidates):
            current[i, j] = False
            try:
                if len(trace_boundary_loops(current[:, :, 0].T.tolist())) == loops:
                    steps.append(dict(x=i, y=j, score=value, skipped=rejected))
                    break
            except ValueError:
                pass
            current[i, j] = True
        else:
            raise ValueError("no admissible removal within this topology")
    return current, dict(holes=loops-1, removed_columns=steps)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    case = json.loads((ROOT / "cases/l-bracket-3d-realized-stress.json").read_text())
    threshold = case["realization"]["threshold"]
    spec = case["constraints"][0]
    results = {}
    for backend in ("serial", "cuda"):
        folder = ROOT / "docs/assets/data/bracket-realization-3d-20261221" / backend
        path = next(folder.glob("*.density.csv"))
        values, anchors = field_and_anchors(path, 20, 2)
        mask, meta = retained_mask(path, 20, 2, threshold)
        limit = int(meta["active_cells"]*case["optimization"]["volume_fraction"])
        original = json.loads(next(folder.glob("*.solid.json")).read_text())
        if mask.T.astype(np.uint8).tobytes() != (folder / original["mask"]).read_bytes():
            raise ValueError("source mask mismatch")
        for policy in ("density", "work"):
            name = f"{backend}-{policy}"
            directory = args.output / name
            directory.mkdir()
            def score(current):
                if policy == "density":
                    return values.mean(axis=2)
                return evaluate_mask(current, meta, threshold, return_work=True)[1].sum(axis=2)
            trimmed, trace = trim(mask, anchors, limit, score)
            trace.update(policy=policy, source_cells=int(mask.sum()), budget_cells=limit,
                         source_field=str(path.relative_to(ROOT)))
            solid = evaluate_mask(trimmed, meta, threshold, output_prefix=directory/name,
                                  stress_specification=spec)
            spacing = (.05, .05, .1)
            trace["before"] = measure(set(map(tuple, np.argwhere(mask))), spacing)
            trace["after"] = measure(set(map(tuple, np.argwhere(trimmed))), spacing)
            trace["max_removed_center_distance"] = float(
                distance_transform_edt(~trimmed, sampling=spacing)[mask].max())
            solid["cleanup"] = trace
            solid["active_fraction"] = solid["solid_cells"]/meta["active_cells"]
            (directory / f"{name}.solid.json").write_text(json.dumps(solid, indent=2, allow_nan=False)+"\n")
            results[name] = dict(active_fraction=solid["active_fraction"],
                                 cells=solid["solid_cells"], compliance=solid["compliance"],
                                 peak=solid["maximum_sampled_von_mises_stress"],
                                 regional=solid["solid_region_response"],
                                 residual=solid["relative_free_residual"],
                                 force_error=solid["force_imbalance"], moment_error=solid["moment_imbalance"])
            if backend == "serial":
                finer = [evaluate_mask(trimmed, meta, threshold, factor, stress_specification=spec)
                         for factor in (2, 3)]
                for state in finer:
                    if not np.isclose(state["solid_volume"], solid["solid_volume"], rtol=1e-10, atol=0):
                        raise ValueError("subdivision changed the solid volume")
                (directory / "refined.json").write_text(json.dumps(finer, indent=2, allow_nan=False)+"\n")
            else:
                for suffix in (".mask.bin", ".stl"):
                    base = "serial-" + policy
                    if (args.output / base / (base+suffix)).read_bytes() != (directory / (name+suffix)).read_bytes():
                        raise ValueError(f"backend geometry mismatch for {policy}")
            print(name, results[name]["compliance"], results[name]["regional"]["value"], flush=True)
    (args.output / "summary.json").write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()

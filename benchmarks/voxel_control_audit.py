#!/usr/bin/env python3
"""Exercise one voxel operation at a time against a tagged cube reference."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.ndimage import distance_transform_edt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from cad_step import export_step
from density_grid_3d import DensityGrid3D
from extrude import write_ascii_stl
from remeshed_volume import reanalyze
from voxel_controls import apply_controls, measure


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    out = parser.parse_args().output
    out.mkdir(parents=True, exist_ok=False)
    reference = np.zeros((7, 4, 4), dtype=bool)
    reference[:4] = True
    tags = {"Support": [[0., 0.], [0., 1.], [0., 1.]],
            "Load": [[1., 1.], [.5, .75], [.5, .75]]}
    fixed = [(0, j, k, "x_min") for j in range(4) for k in range(4)]
    fixed.append((3, 2, 2, "x_max"))
    results = {}
    controls = {
        "smoothing": ((4, 1, 1), dict(smoothing_steps=1)),
        "component": ((6, 1, 1), dict(remove_below=2)),
        "cavity": ((1, 1, 1), dict(fill_holes_at_most=1)),
        "feature": (None, dict(feature_radius=.25)),
    }
    for name, (defect, options) in controls.items():
        source = reference.copy()
        if defect is not None:
            source[defect] = not source[defect]
        grid = DensityGrid3D(7, 4, 4, (0.,)*3, (.25,)*3, (1.75, 1., 1.),
                             source.T.astype(float).tolist())
        final, surface, report = apply_controls(grid, protected_faces=fixed, **options)
        mask = np.asarray(final.density).T.astype(bool)
        if not np.array_equal(mask, reference):
            raise ValueError(f"{name} did not recover the reference cube")
        report["initial"] = measure(set(map(tuple, np.argwhere(source))), grid.spacing)
        report["max_center_distance"] = max(
            float(distance_transform_edt(~a, sampling=grid.spacing)[b].max())
            for a, b in ((source, mask), (mask, source)))
        stl = out/(name+".stl")
        write_ascii_stl(surface, stl)
        report["cad"] = export_step(stl, out/(name+".step"), units="m", tags=tags)
        results[name] = report
    if len({p.read_bytes() for p in out.glob("*.stl")}) != 1:
        raise ValueError("expected one common output geometry")
    record = dict(geometry=dict(enclosed_volume=1.),
                  mesh=dict(origin=[0., 0., 0.], spacing=[.25]*3,
                            physical_dimensions=[1.75, 1., 1.]),
                  attachments=[dict(name="Support", kind="support", face="x_min",
                                    cells=[list(face[:3]) for face in fixed[:-1]]),
                               dict(name="Load", kind="load", face="x_max", cells=[[3, 2, 2]])])
    solid, _ = reanalyze(out/"smoothing.stl", record, .002, "elasticity", force=-.0625)
    if not all(solid[key] <= 1e-8 for key in
               ("force_imbalance", "moment_imbalance", "relative_free_residual")):
        raise ValueError("common output failed equilibrium")
    results["common_solid"] = solid
    (out/"report.json").write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()

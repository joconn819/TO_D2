#!/usr/bin/env python3
"""Compare the two archived cantilever surfaces on independent P1 meshes."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from remeshed_volume import reanalyze


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    base = ROOT / "docs/assets/data/subcell-surface-20261221"
    source = json.loads((base / "comparison.json").read_text())["cantilever"]
    case = json.loads((ROOT / "cases/prismatic-cantilever-3d-24.json").read_text())
    dims = [case["mesh"][k] for k in ("width", "height", "depth")]
    tags = {tag["kind"]: tag for tag in case["realization"]["attachments"]}
    results = {}
    for method in ("voxel", "subcell"):
        record = dict(geometry=dict(enclosed_volume=source[method]["volume"]),
                      mesh=dict(origin=[0., 0., 0.], physical_dimensions=dims),
                      physical_patches=tags)
        results[method] = []
        for i, target in enumerate((.0002, .00005)):
            report, (xy, cells, u) = reanalyze(
                base/f"cantilever-{method}.stl", record, target, "elasticity",
                young=case["material"]["young_modulus"], poisson=case["material"]["poisson_ratio"],
                force=case["load"]["vertical_traction"]*.04, preserve_facets=True)
            if (not all(report[k] <= 1e-8 for k in
                        ("relative_free_residual", "force_imbalance", "moment_imbalance")) or
                    not np.allclose([report["support_area"], report["load_area"],
                                     report["applied_vertical_force"], *report["applied_moment"]],
                                    [1., .04, -.04, .02, 0., -.08], rtol=0, atol=1e-10)):
                raise ValueError(f"patch or equilibrium failure: {report}")
            results[method].append(report)
            np.savez_compressed(args.output/f"{method}-{i}.npz", points=xy, cells=cells, displacement=u)
            (args.output/"report.json").write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")
            print(method, report["tetrahedra"], report["compliance"], flush=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Check finite sink and source transfer on two archived grid solids."""
import argparse
import hashlib
import json
from pathlib import Path
import resource
import time

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import cg

from heat_volume_to_sink_3d_reference import _CORNERS, _element_matrices, ROOT
from remeshed_volume import reanalyze


def grid_solve(mask, patches):
    """Independent trilinear FE assembly on the retained hexahedra of a unit cube."""
    n = len(mask)
    origins = np.argwhere(mask)
    nodes = origins[:, None, :]+_CORNERS
    ids = nodes @ np.array([1, n+1, (n+1)**2])
    used, inverse = np.unique(ids, return_inverse=True)
    dofs = inverse.reshape(ids.shape)
    coords = np.column_stack(np.unravel_index(used, (n+1,)*3))[:, ::-1] / n
    ke, _ = _element_matrices((1/n,)*3, 0.)
    matrix = coo_matrix((np.tile(ke.ravel(), len(dofs)),
                        (np.repeat(dofs, 8, axis=1).ravel(), np.tile(dofs, (1, 8)).ravel())),
                       shape=(len(used),)*2).tocsr()
    fixed = np.zeros(len(used), dtype=bool)
    sink_area = 0.
    sink = patches["sink"]["ranges"]
    for c in np.flatnonzero(origins[:, 0] == 0):
        if all(sink[d][0] <= (origins[c, i]+.5)/n <= sink[d][1]
               for i, d in ((1, "y"), (2, "z"))):
            fixed[dofs[c, _CORNERS[:, 0] == 0]] = True
            sink_area += 1/n**2
    rhs = np.zeros(len(used))
    heater = patches["source"]
    for c in np.flatnonzero(origins[:, 1] == 0):
        # Integrate each linear factor over its clipped physical interval.
        w = np.ones(8)
        for i, d in ((0, "x"), (2, "z")):
            lo, hi = heater["ranges"][d]
            start = origins[c, i]/n
            a, b = max(start, lo), min(start+1/n, hi)
            if b <= a:
                w[:] = 0.
                break
            middle = n*((a+b)/2-start)
            w *= (b-a)*np.where(_CORNERS[:, i], middle, 1-middle)
        rhs[dofs[c]] += w*(_CORNERS[:, 1] == 0)*heater["inward_flux"]
    free = ~fixed
    reduced = matrix[free][:, free]
    state = np.zeros(len(used))
    state[free], info = cg(reduced, rhs[free], M=diags(1/reduced.diagonal()),
                           rtol=1e-10, atol=0, maxiter=20000)
    if info:
        raise ValueError(f"grid CG failed with status {info}")
    residual = matrix @ state-rhs
    heat = float(rhs.sum())
    rate = float(-residual[fixed].sum())
    return dict(nodes=len(used), cells=len(dofs), compliance=float(rhs @ state),
                source_area=heat/heater["inward_flux"], sink_area=sink_area,
                source_centroid=(rhs @ coords/heat).tolist(), volume=len(dofs)/n**3,
                generated_heat=heat, sink_heat_rate=rate, relative_heat_imbalance=abs(rate/heat-1),
                relative_free_residual=float(np.linalg.norm(residual[free])/np.linalg.norm(rhs[free])))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--grid", type=int, choices=(12, 40), required=True)
    parser.add_argument("--method", choices=("grid", "coarse", "fine"), required=True)
    args = parser.parse_args()
    start = time.perf_counter()
    n = args.grid
    folder, prefix, targets = {
        12: ("heat-volume-to-sink-3d-realization", "solid.", (.0002, .00005)),
        40: ("large-heat-realization-20261220", "", (.00002, .00001))}[n]
    path = ROOT / "docs/assets/data" / folder
    record = json.loads((path / ("solid.realization.json" if n == 12 else "record.json")).read_text())
    patches = json.loads((ROOT / "benchmarks/fixtures/heat-finite-patches.json").read_text())
    record["physical_patches"] = patches
    data = (path / (prefix+"mask.bin")).read_bytes()
    if hashlib.sha256(data).hexdigest() != record["mask_artifact"]["sha256"]:
        raise ValueError("mask digest mismatch")
    mask = np.frombuffer(data, dtype=np.uint8).reshape(n, n, n).T
    args.output.mkdir(parents=True, exist_ok=True)
    name = f"{n}-{args.method}"
    if args.method == "grid":
        report = grid_solve(mask, patches)
        np.testing.assert_allclose(report["source_centroid"], [.185, 0., .5], atol=1e-12)
    else:
        target = targets[int(args.method == "fine")]
        report, (points, cells, state) = reanalyze(
            path/"solid.stl", record, target, "heat", source=0.)
        np.savez_compressed(args.output/(name+".npz"), points=points, cells=cells, temperature=state)
    np.testing.assert_allclose([report[k] for k in ("sink_area", "source_area", "generated_heat",
                                                    "sink_heat_rate", "volume")],
                               [.25, .026, .026, .026, mask.sum()/n**3], rtol=1e-8, atol=1e-12)
    if not all(report[k] <= 1e-8 for k in ("relative_free_residual", "relative_heat_imbalance")):
        raise ValueError("equilibrium gate failed")
    report.update(mask_sha256=record["mask_artifact"]["sha256"], patches=patches,
                  seconds_including_output=time.perf_counter()-start,
                  process_peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    (args.output/(name+".json")).write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(name, report["compliance"], report["relative_heat_imbalance"], flush=True)


if __name__ == "__main__":
    main()

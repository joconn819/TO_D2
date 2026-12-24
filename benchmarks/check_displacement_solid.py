#!/usr/bin/env python3
"""Check thresholded active-displacement designs with independent solid Q1 solves."""
import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import label

from displacement_constraint_reference import _shape, _element_dofs, _read_density_vtu
from multiload_cantilever_reference import solve_load_case
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "realization"))
from planar_profile import trace_boundary_loops

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "docs/assets/data/displacement-active-20261224"


def connected_mask(case, density, threshold):
    mesh = case["mesh"]
    nx, ny = mesh["nx"], mesh["ny"]
    if density.shape != (ny, nx) or not 0 < threshold <= 1:
        raise ValueError("invalid density shape or threshold")
    spec = case["constraints"][0]
    if spec["type"] != "displacement_projection":
        raise ValueError("expected displacement projection")
    x, y = spec["point"]["x"] * mesh["width"], spec["point"]["y"] * mesh["height"]
    hx, hy = mesh["width"]/nx, mesh["height"]/ny
    original = density >= threshold
    mask = original.copy()
    mask[:, 0] = True
    patch = case["load"]["patch"]
    low, high = patch["center_y"]-patch["width_y"]/2, patch["center_y"]+patch["width_y"]/2
    load_rows = [j for j in range(ny) if (j+1)/ny > low and j/ny < high]
    mask[load_rows, -1] = True
    # Preserve all cells touching the response point so interpolation uses material.
    for j in range(ny):
        for i in range(nx):
            if i*hx-1e-12 <= x <= (i+1)*hx+1e-12 and j*hy-1e-12 <= y <= (j+1)*hy+1e-12:
                mask[j, i] = True
    added = int(np.count_nonzero(mask & ~original))
    components, _ = label(mask)
    anchors = set(components[:, 0]) | set(components[load_rows, -1])
    if len(anchors) != 1:
        return None, dict(status="rejected", reason="disconnected attachments", attachment_cells_added=added)
    kept = components == next(iter(anchors))
    # A disconnected response region cannot supply the requested point value.
    i, j = min(nx-1, int(x/hx)), min(ny-1, int(y/hy))
    if not kept[j, i]:
        return None, dict(status="rejected", reason="disconnected response point", attachment_cells_added=added)
    return kept, dict(attachment_cells_added=added, isolated_cells_removed=int(np.count_nonzero(mask & ~kept)))


def minimum_connected_volume(case, density):
    """Find the least-volume connected mask across all inclusive density levels."""
    levels = np.unique(np.concatenate(([1.0], density[density > 0])))
    low, high = 0, len(levels)
    while low < high:
        mid = (low + high)//2
        kept, _ = connected_mask(case, density, float(levels[mid]))
        if kept is not None:
            low = mid+1
        else:
            high = mid
    if low == 0:
        raise ValueError("even the full mask is disconnected")
    threshold = float(levels[low-1])
    kept, details = connected_mask(case, density, threshold)
    return dict(last_connected_threshold=threshold, minimum_connected_cells=int(kept.sum()),
                total_cells=int(kept.size), minimum_connected_volume=float(kept.mean()), **details)


def budget_candidates(case, density, limit):
    """Evaluate every distinct threshold mask within the connected volume budget."""
    levels = np.unique(np.concatenate(([1.0], density[density > 0])))
    levels = levels[levels <= limit["last_connected_threshold"]][::-1]
    records = []
    budget = case["optimization"]["volume_fraction"]
    for threshold in levels:
        kept, _ = connected_mask(case, density, float(threshold))
        if kept is None:
            raise ArithmeticError("connectivity changed unexpectedly")
        if kept.mean() > budget+1e-9:
            break
        records.append(dict(threshold=float(threshold), **evaluate(case, density, float(threshold))))
    return records


def evaluate(case, density, threshold):
    kept, details = connected_mask(case, density, threshold)
    if kept is None:
        return details
    spec, mesh = case["constraints"][0], case["mesh"]
    nx, ny = mesh["nx"], mesh["ny"]
    x, y = spec["point"]["x"] * mesh["width"], spec["point"]["y"] * mesh["height"]
    hx, hy = mesh["width"]/nx, mesh["height"]/ny
    i, j = min(nx-1, int(x/hx)), min(ny-1, int(y/hy))
    try:
        trace_boundary_loops(kept.tolist())
    except ValueError as error:
        return dict(status="rejected", reason=str(error), **details)
    result = solve_load_case(case, case["load"], np.ones_like(density),
                             solid_mask=kept, return_displacement=True)
    shape, _, _ = _shape(2*(x-i*hx)/hx-1, 2*(y-j*hy)/hy-1)
    direction = np.asarray(spec["direction"], dtype=float)
    direction /= np.linalg.norm(direction)
    projection = float(direction @ (shape @ result.pop("displacement")[_element_dofs(i, j, nx)].reshape(4, 2)))
    if max(result["relative_free_residual"], result["relative_vertical_force_imbalance"]) > 1e-8:
        raise ArithmeticError("solid equilibrium failed")
    return dict(status="valid", volume_fraction=float(kept.mean()),
                **details,
                displacement_projection=projection, displacement_bound=spec["upper_bound"],
                displacement_feasible=projection <= spec["upper_bound"]*(1+2e-6),
                volume_feasible=float(kept.mean()) <= case["optimization"]["volume_fraction"]+1e-9,
                **result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    records = {}
    for nx, case_file, field in [
        (32, "displacement-active-stage3.json", DATA/"stage3-serial/displacement-active-stage3.vtu"),
        (64, "displacement-active-64x32.json", DATA/"mesh64/serial/displacement-active-64x32.vtu")]:
        case = json.loads((ROOT/"cases"/case_file).read_text())
        density = _read_density_vtu(field, nx, nx//2)
        limit = minimum_connected_volume(case, density)
        records[str(nx)] = dict(case=case_file, density_sha256=hashlib.sha256(
            density.astype("<f8").tobytes()).hexdigest(),
            connected_limit=limit,
            limit_evaluation=evaluate(case, density, limit["last_connected_threshold"]),
            budget_candidates=budget_candidates(case, density, limit),
            thresholds={str(t): evaluate(case, density, t) for t in (.2, .3, .4, .5, .6)})
    args.output.write_text(json.dumps(records, indent=2)+"\n")


if __name__ == "__main__":
    main()

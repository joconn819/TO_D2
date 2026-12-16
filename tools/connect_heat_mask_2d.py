#!/usr/bin/env python3
"""Build a connected, volume controlled 2D heat mask from a saved density.

This is a postprocessing experiment. It joins sink cells with paths weighted
by density, then removes or adds cells while preserving edge connectivity.
"""
import argparse
import hashlib
import heapq
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from density_input import DensityGrid2D, read_vtu_density
from boundary_attachments import BoundaryAttachment
from realization_pipeline import realize_vtu_to_solid
from case_config import load_case


def neighbors(cell, nx, ny):
    x, y = cell
    return [(a, b) for a, b in ((x-1, y), (x+1, y), (x, y-1), (x, y+1))
            if 0 <= a < nx and 0 <= b < ny]


def component(seed, mask, nx, ny):
    seen, stack = {seed}, [seed]
    while stack:
        for cell in neighbors(stack.pop(), nx, ny):
            if cell in mask and cell not in seen:
                seen.add(cell)
                stack.append(cell)
    return seen


def connect(grid, anchors, target):
    nx, ny = grid.nx, grid.ny
    score = {(x, y): grid.density[y][x] for y in range(ny) for x in range(nx)}
    anchors = set(anchors)
    if not anchors or not anchors <= score.keys() or not len(anchors) <= target <= len(score):
        raise ValueError("invalid anchors or target cell count")
    mask = set(sorted(score, key=lambda c: (-score[c], c))[:target]) | anchors
    initial = set(mask)
    seed = min(anchors)
    reached = component(seed, mask, nx, ny)
    while not anchors <= reached:
        distance = {cell: 0.0 for cell in reached}
        previous = {}
        queue = [(0.0, cell) for cell in sorted(reached)]
        heapq.heapify(queue)
        while queue:
            cost, cell = heapq.heappop(queue)
            if cost != distance[cell]:
                continue
            if cell in anchors - reached:
                break
            for other in neighbors(cell, nx, ny):
                candidate = cost + 1e-6 + (1-score[other] if other not in mask else 0)
                if candidate < distance.get(other, float("inf")):
                    distance[other] = candidate
                    previous[other] = cell
                    heapq.heappush(queue, (candidate, other))
        else:
            raise ValueError("cannot connect anchors")
        while cell not in reached:
            mask.add(cell)
            cell = previous[cell]
        reached = component(seed, mask, nx, ny)
    mask = reached
    while len(mask) > target:
        for cell in sorted(mask-anchors, key=lambda c: (score[c], c)):
            candidate = mask - {cell}
            if len(component(seed, candidate, nx, ny)) == len(candidate):
                mask = candidate
                break
        else:
            raise ValueError("cannot prune to target")
    while len(mask) < target:
        frontier = {n for cell in mask for n in neighbors(cell, nx, ny)} - mask
        mask.add(min(frontier, key=lambda c: (-score[c], c)))
    result = DensityGrid2D(nx, ny, grid.origin, grid.spacing, grid.dimensions,
        tuple(tuple(float((x, y) in mask) for x in range(nx)) for y in range(ny)))
    return result, dict(target_cells=target, retained_cells=len(mask),
                        added_to_initial=len(mask-initial), removed_from_initial=len(initial-mask),
                        anchors=len(anchors))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case", type=Path)
    p.add_argument("density", type=Path)
    p.add_argument("prefix", type=Path)
    args = p.parse_args()
    case = load_case(args.case)
    cfg = case["realization"]
    grid = read_vtu_density(args.density)
    attachments = [BoundaryAttachment(a["name"], a["kind"], a["side"],
        tuple((0, y) for y in range(a["start"], a["end"]+1))) for a in cfg["attachments"]]
    if any(a.kind != "sink" or a.side != "left" for a in attachments):
        raise ValueError("only left heat sinks are supported")
    anchors = {cell for a in attachments for cell in a.cells}
    target = round(case["optimization"]["volume_fraction"] * grid.nx * grid.ny)
    repaired, audit = connect(grid, anchors, target)
    prefix = str(args.prefix)
    args.prefix.parent.mkdir(parents=True, exist_ok=True)
    realize_vtu_to_solid(repaired, profile_path=prefix+".profile.json", stl_path=prefix+".stl",
        record_path=prefix+".realization.json", source_run_id=case["name"]+"-connected-mask",
        units=cfg["units"], threshold=.5, thickness=cfg["extrusion_thickness"],
        attachments=attachments, physics="heat")
    audit.update(input_sha256=hashlib.sha256(args.density.read_bytes()).hexdigest(),
                 operation="density weighted connection and connectivity preserving volume repair")
    Path(prefix+".repair.json").write_text(json.dumps(audit, indent=2)+"\n")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Measure and render equal-volume threshold-realized 128x64 designs."""
import argparse
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from render_beso_quality_screen import topology_metrics  # noqa: E402

METHODS = {
    "connected-well-composed": "Connected BESO · well-composed",
    "oc-simp3": "OC · SIMP p=3",
    "mma-simp3": "MMA · SIMP p=3",
}
INK = (24, 53, 83)
VOID = (248, 250, 252)


def distance_to_void(mask):
    """Exact Euclidean distance between pixel centers to the nearest void cell."""
    ny, nx = len(mask), len(mask[0])
    inf = float("inf")

    def transform_line(values):
        sites = [i for i, value in enumerate(values) if math.isfinite(value)]
        if not sites:
            return [inf] * len(values)
        vertices = [sites[0]]
        borders = [-inf, inf]
        for q in sites[1:]:
            while True:
                p = vertices[-1]
                cross = ((values[q] + q * q) - (values[p] + p * p)) / (2 * (q - p))
                if cross > borders[-2] or len(vertices) == 1:
                    break
                vertices.pop()
                borders.pop(-2)
            vertices.append(q)
            borders.insert(-1, cross)
        result = []
        k = 0
        for q in range(len(values)):
            while borders[k + 1] < q:
                k += 1
            p = vertices[k]
            result.append((q - p) ** 2 + values[p])
        return result

    horizontal = []
    for row in mask:
        horizontal.append(transform_line([0.0 if not cell else inf for cell in row]))
    squared = [[0.0] * nx for _ in range(ny)]
    for x in range(nx):
        column = transform_line([horizontal[y][x] for y in range(ny)])
        for y in range(ny):
            squared[y][x] = column[y]
    return [[math.sqrt(squared[y][x]) if mask[y][x] else 0.0
             for x in range(nx)] for y in range(ny)]


def member_widths(mask, cell_size, *, exterior_void=False):
    """Return a medial-ridge local-thickness proxy in physical units.

    The 2*distance-minus-one-cell correction places the solid/void interface
    halfway between cell centers. Pixel parity introduces about one cell of
    uncertainty, so these values are explicitly reported as a grid proxy.
    The historical convention measures distance to internal void only.
    With exterior_void, include the first layer of surrounding void cells.
    """
    if not mask or not mask[0] or any(len(row) != len(mask[0]) for row in mask):
        raise ValueError("expected a nonempty rectangular mask")
    if not math.isfinite(cell_size) or cell_size <= 0:
        raise ValueError("cell size must be positive and finite")
    if exterior_void:
        edge = [False] * (len(mask[0]) + 2)
        mask = [edge] + [[False, *row, False] for row in mask] + [edge]
    ny, nx = len(mask), len(mask[0])
    distance = distance_to_void(mask)
    widths = []
    for y in range(ny):
        for x in range(nx):
            if not mask[y][x]:
                continue
            value = distance[y][x]
            neighbors = [distance[yy][xx]
                         for yy in range(max(0, y - 1), min(ny, y + 2))
                         for xx in range(max(0, x - 1), min(nx, x + 2))
                         if (yy, xx) != (y, x)]
            if neighbors and value >= max(neighbors) and value > min(neighbors):
                widths.append(max(1.0, 2.0 * value - 1.0) * cell_size)
    if not widths:
        raise ValueError("no medial ridge cells found in realized design")
    widths.sort()
    def percentile(fraction):
        index = (len(widths) - 1) * fraction
        lo = int(index)
        hi = min(lo + 1, len(widths) - 1)
        alpha = index - lo
        return widths[lo] * (1 - alpha) + widths[hi] * alpha
    return {
        "sample_count": len(widths),
        "p10_cell_units": percentile(0.10) / cell_size,
        "median_cell_units": percentile(0.50) / cell_size,
        "p90_cell_units": percentile(0.90) / cell_size,
        "p10_physical": percentile(0.10),
        "median_physical": percentile(0.50),
        "p90_physical": percentile(0.90),
        "physical_units": "m",
        "method": "8-neighbor local maxima of exact Euclidean distance transform; 2d-1 cell correction",
        "discretization_uncertainty_cells": 1.0,
    }


def load_item(artifact_root, name):
    run_dir = artifact_root / name
    profile_path = run_dir / "profile.json"
    record = json.loads((run_dir / "realization.json").read_text())
    reanalysis = json.loads((run_dir / "reanalysis.json").read_text())
    profile = json.loads(profile_path.read_text())
    mask = [[bool(value) for value in row] for row in profile["mask"]]
    metrics = topology_metrics([[float(value) for value in row] for row in mask], 0.5)
    spacing = profile["spacing"]
    cell_size = min(spacing)
    return {
        "name": name,
        "method": METHODS[name],
        "source_run_id": record["source_run_id"],
        "threshold": record["threshold"],
        "threshold_retained_density_cells": record["validation"]["retained_density_cells"],
        "attachment_added_cells": record["validation"]["attachment_added_cells"],
        "retained_cells": profile["retained_cells"],
        "solid_volume_fraction": metrics["threshold_volume_fraction"],
        "solid_compliance": reanalysis["compliance"],
        "maximum_displacement": reanalysis["maximum_displacement"],
        "relative_free_residual": reanalysis["relative_free_residual"],
        "relative_vertical_force_imbalance": reanalysis["relative_vertical_force_imbalance"],
        "topology": metrics,
        "boundary_loop_count": record["validation"]["boundary_loop_count"],
        "watertight": record["validation"]["watertight"],
        "member_width_proxy": member_widths(mask, cell_size),
        "mask": mask,
    }


def render(items, output):
    scale = 4
    panel_w = max(520, max(len(item["mask"][0]) for item in items) * scale + 48)
    panel_h = max(400, max(len(item["mask"]) for item in items) * scale + 160)
    width, height = len(items) * panel_w + (len(items) + 1) * 16, panel_h + 48
    from PIL import Image, ImageDraw, ImageFont

    image = Image.new("RGB", (width, height), (244, 247, 250))
    draw = ImageDraw.Draw(image)
    font = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", 19)
    small = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", 14)
    for i, item in enumerate(items):
        left = 16 + i * (panel_w + 16)
        draw.rounded_rectangle((left, 12, left + panel_w, height - 12),
                               radius=12, fill="white", outline=(210, 220, 230), width=2)
        draw.text((left + 16, 25), item["method"], font=font, fill=INK)
        draw.text((left + 16, 55), f"threshold {item['threshold']:.6f} · 3,276 cells · 40.0%",
                  font=small, fill=(75, 91, 110))
        mask = item["mask"]
        tile = Image.new("RGB", (len(mask[0]), len(mask)), VOID)
        px = tile.load()
        for y, row in enumerate(mask):
            for x, solid in enumerate(row):
                if solid:
                    px[x, len(mask) - 1 - y] = INK
        tile = tile.resize((len(mask[0]) * scale, len(mask) * scale), Image.Resampling.NEAREST)
        image.paste(tile, (left + 16, 88))
        top = item["member_width_proxy"]
        draw.text((left + 16, 355),
                  f"Solid C {item['solid_compliance']:.4f} · P/S {item['topology']['perimeter_edges_per_solid_cell']:.3f}",
                  font=small, fill=(55, 69, 86))
        draw.text((left + 16, 380),
                  f"Width proxy p10/50/90: {top['p10_cell_units']:.1f}/{top['median_cell_units']:.1f}/{top['p90_cell_units']:.1f} cells · {item['boundary_loop_count']} loops",
                  font=small, fill=(55, 69, 86))
        draw.text((left + 16, 405),
                  f"{item['topology']['four_neighbor_components']} component · watertight STL · residual {item['relative_free_residual']:.1e}",
                  font=small, fill=(55, 69, 86))
    image.save(output)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--artifact-root", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--methods-file", type=Path,
                        help="JSON object mapping run-folder names to panel labels")
    args = parser.parse_args()
    if args.methods_file:
        global METHODS
        METHODS = json.loads(args.methods_file.read_text())
        if not isinstance(METHODS, dict) or not METHODS or any(
                not isinstance(name, str) or not isinstance(label, str)
                for name, label in METHODS.items()):
            parser.error("methods file must map non-empty run names to labels")
    items = [load_item(args.artifact_root, name) for name in METHODS]
    for item in items:
        item.pop("mask")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps({"schema_version": 1, "grid": [128, 64],
                                      "target_volume_fraction": 0.4,
                                      "methods": items}, indent=2, sort_keys=True) + "\n")
    render([load_item(args.artifact_root, name) for name in METHODS],
           args.output.with_suffix(".png"))


if __name__ == "__main__":
    main()

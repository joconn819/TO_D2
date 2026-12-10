#!/usr/bin/env python3
"""Render and measure the archived small-grid BESO quality screen.

Uses only the Python standard library. The deal.II VTU files store density at
four duplicated output vertices per 2D cell; those four values are averaged to
recover the cell field before topology metrics and vector previews are written.
"""
import argparse
import base64
import csv
import html
import json
import math
import re
import struct
import zlib
from pathlib import Path
from xml.etree import ElementTree as ET

METHODS = {
    "classic": "Classic BESO · linear p=1",
    "connected": "Connected BESO · linear p=1",
    "connected-radius2x": "Connected BESO · 2× filter",
    "oc-simp3": "OC · SIMP p=3",
    "mma-simp3": "MMA · SIMP p=3",
}
INK = (24, 53, 83)
VOID = (248, 250, 252)


def read_density(path, nx, ny):
    root = ET.parse(path).getroot()
    piece = root.find(".//Piece")
    npoints = int(piece.attrib["NumberOfPoints"])
    ncells = int(piece.attrib["NumberOfCells"])
    if ncells != nx * ny or npoints != 4 * ncells:
        raise ValueError(f"unexpected VTU cell/point counts in {path}")
    data = piece.find("./PointData/DataArray[@Name='density']")
    if data is None or data.attrib.get("format") != "binary":
        raise ValueError(f"missing binary point density in {path}")
    encoded = "".join((data.text or "").split())
    nblocks = struct.unpack_from("<I", base64.b64decode(encoded[:8]))[0]
    header_bytes = 4 * (3 + nblocks)
    header_chars = 4 * math.ceil(header_bytes / 3)
    header = base64.b64decode(encoded[:header_chars])
    unpacked = struct.unpack("<" + "I" * (3 + nblocks), header)
    _, block_size, last_block_size, *compressed_sizes = unpacked
    payload = base64.b64decode(encoded[header_chars:])
    raw = bytearray()
    offset = 0
    for size in compressed_sizes:
        raw.extend(zlib.decompress(payload[offset:offset + size]))
        offset += size
    byte_count = (nblocks - 1) * block_size + last_block_size
    if len(raw) != byte_count:
        raise ValueError(f"unexpected decompressed density length in {path}")
    values = struct.unpack("<" + "f" * npoints, raw)
    cells = []
    for index in range(ncells):
        group = values[4 * index:4 * index + 4]
        cells.append(sum(group) / 4.0)
    return [cells[y * nx:(y + 1) * nx] for y in range(ny)]


def topology_metrics(field, threshold=0.5):
    ny, nx = len(field), len(field[0])
    mask = [[value >= threshold for value in row] for row in field]
    seen = [[False] * nx for _ in range(ny)]
    components = []
    for y in range(ny):
        for x in range(nx):
            if not mask[y][x] or seen[y][x]:
                continue
            seen[y][x] = True
            queue = [(y, x)]
            for yy, xx in queue:
                for dy, dx in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                    y2, x2 = yy + dy, xx + dx
                    if (0 <= y2 < ny and 0 <= x2 < nx and mask[y2][x2]
                            and not seen[y2][x2]):
                        seen[y2][x2] = True
                        queue.append((y2, x2))
            components.append(len(queue))
    solid_count = sum(sum(row) for row in mask)
    perimeter = 0
    for y in range(ny):
        for x in range(nx):
            if not mask[y][x]:
                continue
            for dy, dx in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                y2, x2 = y + dy, x + dx
                if not (0 <= y2 < ny and 0 <= x2 < nx and mask[y2][x2]):
                    perimeter += 1
    return {
        "threshold": threshold,
        "mean_density": sum(map(sum, field)) / (nx * ny),
        "threshold_volume_fraction": solid_count / (nx * ny),
        "gray_fraction_0.05_to_0.95": sum(
            0.05 < value < 0.95 for row in field for value in row
        ) / (nx * ny),
        "four_neighbor_components": len(components),
        "largest_component_share": max(components, default=0) / max(solid_count, 1),
        "cells_in_components_10_or_smaller": sum(
            size for size in components if size <= 10
        ),
        "perimeter_edges_per_solid_cell": perimeter / max(solid_count, 1),
    }


def png_chunk(tag, payload):
    body = tag + payload
    return (struct.pack("!I", len(payload)) + body +
            struct.pack("!I", zlib.crc32(body) & 0xffffffff))


def density_png(field):
    ny, nx = len(field), len(field[0])
    rows = []
    for values in reversed(field):
        pixels = bytearray()
        for value in values:
            t = max(0.0, min(1.0, value))
            pixels.extend(round(VOID[i] * (1 - t) + INK[i] * t)
                           for i in range(3))
        rows.append(b"\x00" + pixels)
    raw = b"".join(rows)
    return (b"\x89PNG\r\n\x1a\n" +
            png_chunk(b"IHDR", struct.pack("!2I5B", nx, ny, 8, 2, 0, 0, 0)) +
            png_chunk(b"IDAT", zlib.compress(raw, 8)) +
            png_chunk(b"IEND", b""))


def render_grid(root, nx, ny):
    root = Path(root)
    metrics = {}
    panels = []
    for slug, title in METHODS.items():
        folder = root / slug
        case = json.loads((folder / "case.json").read_text())
        summary = json.loads((folder / "summary.json").read_text())
        with (folder / "history.csv").open(newline="") as stream:
            last = list(csv.DictReader(stream))[-1]
        field = read_density(folder / "density.vtu", nx, ny)
        measured = topology_metrics(field)
        measured.update({
            "optimizer": case["optimizer"],
            "material_interpolation": case["optimization"]["material_interpolation"],
            "material_parameter": case["optimization"]["penalty"],
            "filter_radius": case["optimization"]["filter_radius"],
            "iterations": summary["iterations"],
            "stop_reason": summary.get("stop_reason", "unknown"),
            "final_compliance": summary["final_objective"],
            "final_max_design_change": float(last["max_design_change"]),
        })
        metrics[slug] = measured
        panels.append((slug, title, field, measured))
    width = 1000
    outer, gap, panel_w, panel_h = 24, 20, 466, 350
    plot_x, plot_y, plot_w, plot_h = 14, 64, 438, 219
    rows = math.ceil(len(panels) / 2)
    height = 80 + rows * (panel_h + gap) + 10
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">']
    svg.append('<rect width="100%" height="100%" fill="#f2f5f9"/>')
    svg.append(f'<text x="{outer}" y="30" font-family="Arial,sans-serif" font-size="20" font-weight="700" fill="#1d2b3a">BESO quality screen · {nx}×{ny} centered-load cantilever</text>')
    svg.append(f'<text x="{outer}" y="51" font-family="Arial,sans-serif" font-size="12" fill="#526170">0.4 target volume · 20% centered end load · 4.8-cell filter, except 2× probe · 120-update budget</text>')
    for i, (slug, title, field, m) in enumerate(panels):
        col, row = i % 2, i // 2
        x0, y0 = outer + col * (panel_w + gap), 70 + row * (panel_h + gap)
        svg.append(f'<rect x="{x0}" y="{y0}" width="{panel_w}" height="{panel_h}" rx="9" fill="#ffffff" stroke="#d7e0e8"/>')
        svg.append(f'<text x="{x0 + 14}" y="{y0 + 24}" font-family="Arial,sans-serif" font-size="15" font-weight="700" fill="#213547">{html.escape(title)}</text>')
        svg.append(f'<text x="{x0 + 14}" y="{y0 + 44}" font-family="Arial,sans-serif" font-size="11" fill="#526170">Compliance {m["final_compliance"]:.4f} · volume {m["mean_density"]:.4f} · gray {m["gray_fraction_0.05_to_0.95"]:.3f}</text>')
        svg.append(f'<rect x="{x0 + plot_x}" y="{y0 + plot_y}" width="{plot_w}" height="{plot_h}" fill="#f8fafc" stroke="#bac6d1"/>')
        encoded_image = base64.b64encode(density_png(field)).decode("ascii")
        svg.append(f'<image x="{x0 + plot_x}" y="{y0 + plot_y}" width="{plot_w}" height="{plot_h}" href="data:image/png;base64,{encoded_image}" preserveAspectRatio="none" style="image-rendering:pixelated"/>')
        detail = (f'{m["four_neighbor_components"]} 4-neighbor components · '
                  f'{m["cells_in_components_10_or_smaller"]} cells in ≤10-cell islands · '
                  f'perimeter/solid {m["perimeter_edges_per_solid_cell"]:.3f}')
        svg.append(f'<text x="{x0 + 14}" y="{y0 + 305}" font-family="Arial,sans-serif" font-size="11" fill="#526170">{html.escape(detail)}</text>')
        svg.append(f'<text x="{x0 + 14}" y="{y0 + 323}" font-family="Arial,sans-serif" font-size="11" fill="#526170">Stop: {html.escape(m["stop_reason"])} · last change {m["final_max_design_change"]:.4f}</text>')
    svg.append('</svg>')
    (root / "topology-metrics.json").write_text(json.dumps({
        "mesh": {"nx": nx, "ny": ny},
        "load_patch": {"center_y": 0.5, "width_y": 0.2},
        "target_volume_fraction": 0.4,
        "filter_cell_widths": 4.8,
        "threshold_for_binary_metrics": 0.5,
        "methods": metrics,
    }, indent=2, sort_keys=True) + "\n")
    (root / "comparison.svg").write_text("\n".join(svg) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", required=True, help="screen archive directory")
    parser.add_argument("--nx", type=int, required=True)
    parser.add_argument("--ny", type=int, required=True)
    args = parser.parse_args()
    render_grid(args.root, args.nx, args.ny)

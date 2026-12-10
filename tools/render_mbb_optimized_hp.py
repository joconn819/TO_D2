#!/usr/bin/env python3
"""Render matched optimized half-MBB Q1/Q2 60×20 density fields."""

import argparse
import html
import json
from pathlib import Path

from render_beso_quality_screen import read_density


INK = (27, 55, 91)
VOID = (246, 248, 251)


def color(value):
    channels = [round(VOID[i] * (1.0 - value) + INK[i] * value) for i in range(3)]
    return "#" + "".join(f"{channel:02x}" for channel in channels)


def render(root, output):
    root = Path(root)
    panels = []
    for degree in (1, 2):
        folder = root / f"q{degree}"
        field = read_density(folder / "density.vtu", 60, 20)
        summary = json.loads((folder / "summary.json").read_text())
        manifest = json.loads((folder / "manifest.json").read_text())
        dofs = manifest["measurements"]["optimization_dofs"]
        panels.append((degree, field, summary, dofs))

    cell = 12
    panel_w, panel_h, gap = 60 * cell, 20 * cell, 54
    width, height = panel_w + 120, 2 * (panel_h + gap) + 60
    out = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" role="img" aria-labelledby="title desc">',
        '<title id="title">Matched optimized half-MBB Q1 and Q2 density fields</title>',
        '<desc id="desc">Two optimized density fields on the same 60 by 20 design grid. Both use 50 percent volume, SIMP penalty three, a physical filter radius of 0.075, and OC. The Q2 analysis response is higher and the thresholded topology differs.</desc>',
        '<rect width="100%" height="100%" fill="#fff"/>',
        '<style>text{font-family:system-ui,sans-serif;fill:#183553}.head{font-size:20px;font-weight:700}.sub{font-size:14px;fill:#526170}.cell{shape-rendering:crispEdges}</style>',
        '<text class="head" x="60" y="30">Half-MBB optimization · shared 60×20 design grid</text>',
    ]
    for i, (degree, field, summary, dofs) in enumerate(panels):
        y0 = 50 + i * (panel_h + gap)
        header = (f'Q{degree} · compliance {summary["final_objective"]:.4f} · '
                  f'{summary["iterations"]} updates · {dofs:,} analysis DoFs')
        out.append(f'<text class="sub" x="60" y="{y0+17}">{html.escape(header)}</text>')
        grid_y = y0 + 25
        for row, values in enumerate(field):
            for col, value in enumerate(values):
                x = 60 + col * cell
                y = grid_y + row * cell
                out.append(f'<rect class="cell" x="{x}" y="{y}" width="{cell}" height="{cell}" fill="{color(value)}"/>')
        out.append(f'<rect x="60" y="{grid_y}" width="{panel_w}" height="{panel_h}" fill="none" stroke="#8796a8"/>')
    out.append('</svg>')
    Path(output).write_text("\n".join(out) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    render(args.root, args.output)


if __name__ == "__main__":
    main()

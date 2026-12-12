#!/usr/bin/env python3
"""Render a two-load cantilever density VTU as a standalone SVG."""

import argparse
from html import escape
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from density_input import read_vtu_density  # noqa: E402


VOID = (248, 250, 252)
SOLID = (24, 53, 83)


def color(value):
    value = max(0.0, min(1.0, float(value)))
    channels = [round(a + value * (b - a)) for a, b in zip(VOID, SOLID)]
    return "#" + "".join(f"{channel:02x}" for channel in channels)


def render(vtu_path, output_path, title, updates):
    grid = read_vtu_density(vtu_path)
    margin_x, margin_y = 64, 74
    cell = 8
    plot_width = grid.nx * cell
    plot_height = grid.ny * cell
    width, height = plot_width + 170, plot_height + 150
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" '
        'role="img" aria-labelledby="title desc">',
        f'<title id="title">{escape(title)}</title>',
        f'<desc id="desc">Optimized Q1 density on a {grid.nx} by {grid.ny} '
        'cantilever grid. Two separate downward tractions each act over the '
        'center 20 percent of the right edge; the left edge is clamped.</desc>',
        '<rect width="100%" height="100%" fill="#f4f7fb"/>',
        f'<text x="{margin_x}" y="34" fill="#183553" '
        'font-family="system-ui,sans-serif" font-size="20" font-weight="700">'
        f'{escape(title)}</text>',
        f'<text x="{margin_x}" y="55" fill="#526170" '
        'font-family="system-ui,sans-serif" font-size="13">'
        f'{grid.nx} × {grid.ny} cells · {updates} OC updates · physical filter radius 0.15</text>',
        '<rect x="58" y="70" width="100%" height="100%" fill="#fff" '
        'stroke="#d5dee7" rx="10"/>',
    ]
    for row, values in enumerate(reversed(grid.density)):
        for column, value in enumerate(values):
            parts.append(
                f'<rect x="{margin_x + column * cell}" '
                f'y="{margin_y + row * cell}" width="{cell}" height="{cell}" '
                f'fill="{color(value)}" stroke="#c4ced8" stroke-width="0.35"/>'
            )

    x_right = margin_x + plot_width
    for center in (0.75, 0.25):
        y_top = margin_y + (1.0 - (center + 0.1)) * plot_height
        y_bottom = margin_y + (1.0 - (center - 0.1)) * plot_height
        y_mid = 0.5 * (y_top + y_bottom)
        parts.extend([
            f'<rect x="{x_right - 4}" y="{y_top:.2f}" width="8" '
            f'height="{y_bottom - y_top:.2f}" fill="#d45346" opacity="0.22"/>',
            f'<line x1="{x_right + 15}" y1="{y_mid - 18:.2f}" '
            f'x2="{x_right + 15}" y2="{y_mid + 9:.2f}" '
            'stroke="#b33b2e" stroke-width="2.2"/>',
            f'<path d="M {x_right + 10} {y_mid + 3:.2f} '
            f'L {x_right + 15} {y_mid + 10:.2f} '
            f'L {x_right + 20} {y_mid + 3:.2f}" fill="none" '
            'stroke="#b33b2e" stroke-width="2.2"/>',
            f'<text x="{x_right + 24}" y="{y_mid + 4:.2f}" fill="#8d3027" '
            'font-family="system-ui,sans-serif" font-size="12">−0.2</text>',
        ])
    parts.extend([
        f'<path d="M {margin_x - 13} {margin_y + plot_height - 2} '
        f'L {margin_x} {margin_y + plot_height - 2} '
        f'L {margin_x - 6.5} {margin_y + plot_height + 9} Z" fill="#526170"/>',
        f'<text x="{margin_x}" y="{height - 24}" fill="#526170" '
        'font-family="system-ui,sans-serif" font-size="12">0 · void</text>',
        f'<defs><linearGradient id="density"><stop offset="0" stop-color="{color(0)}"/>'
        f'<stop offset="1" stop-color="{color(1)}"/></linearGradient></defs>',
        f'<rect x="{margin_x + 78}" y="{height - 38}" width="160" height="10" '
        'fill="url(#density)" stroke="#b8c4d1" stroke-width="0.5"/>',
        f'<text x="{margin_x + 246}" y="{height - 24}" fill="#526170" '
        'font-family="system-ui,sans-serif" font-size="12">1 · solid</text>',
        '</svg>',
    ])
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text("\n".join(parts) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("vtu", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--title", default="Two-load cantilever · centered 20% patches")
    parser.add_argument("--updates", type=int, required=True)
    args = parser.parse_args()
    render(args.vtu, args.output, args.title, args.updates)


if __name__ == "__main__":
    main()

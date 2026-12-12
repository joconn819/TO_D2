#!/usr/bin/env python3
"""Render the full-MBB Q1 density VTU as an accessible standalone SVG."""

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


def render(vtu_path, output_path, title):
    grid = read_vtu_density(vtu_path)
    margin_x, margin_y = 76, 62
    cell = 9
    plot_width = grid.nx * cell
    plot_height = grid.ny * cell
    width, height = plot_width + 2 * margin_x, plot_height + margin_y + 88
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" '
        'role="img" aria-labelledby="title desc">',
        f'<title id="title">{escape(title)}</title>',
        f'<desc id="desc">Optimized Q1 full-domain MBB density field on a '
        f'{grid.nx} by {grid.ny} grid. A downward unit point load acts at the '
        'top center; the lower corners are supported.</desc>',
        '<rect width="100%" height="100%" fill="#f4f7fb"/>',
        f'<text x="{margin_x}" y="34" fill="#183553" '
        'font-family="system-ui,sans-serif" font-size="20" '
        f'font-weight="700">{escape(title)}</text>',
        f'<text x="{margin_x}" y="54" fill="#526170" '
        'font-family="system-ui,sans-serif" font-size="13">'
        f'{grid.nx} × {grid.ny} cells · final physical density · centered unit load</text>',
    ]
    # Convert the lower-origin structured field to SVG's upper-origin rows.
    for row, values in enumerate(reversed(grid.density)):
        for column, value in enumerate(values):
            parts.append(
                f'<rect x="{margin_x + column * cell}" '
                f'y="{margin_y + row * cell}" width="{cell}" height="{cell}" '
                f'fill="{color(value)}" stroke="#c4ced8" stroke-width="0.45"/>'
            )
    x_center = margin_x + plot_width / 2
    y_top = margin_y
    parts.extend([
        f'<line x1="{x_center}" y1="{y_top - 23}" x2="{x_center}" '
        f'y2="{y_top - 3}" stroke="#b33b2e" stroke-width="2.2"/>',
        f'<path d="M {x_center - 5} {y_top - 10} L {x_center} {y_top - 3} '
        f'L {x_center + 5} {y_top - 10}" fill="none" stroke="#b33b2e" '
        'stroke-width="2.2"/>',
        f'<text x="{x_center + 9}" y="{y_top - 8}" fill="#8d3027" '
        'font-family="system-ui,sans-serif" font-size="12">−1</text>',
        f'<path d="M {margin_x - 13} {margin_y + plot_height - 2} '
        f'L {margin_x} {margin_y + plot_height - 2} '
        f'L {margin_x - 6.5} {margin_y + plot_height + 9} Z" fill="#526170"/>',
        f'<path d="M {margin_x + plot_width} {margin_y + plot_height - 2} '
        f'L {margin_x + plot_width + 13} {margin_y + plot_height - 2} '
        f'L {margin_x + plot_width + 6.5} {margin_y + plot_height + 9} Z" fill="#526170"/>',
        f'<text x="{margin_x}" y="{height - 40}" fill="#526170" '
        'font-family="system-ui,sans-serif" font-size="12">0 · void</text>',
        f'<defs><linearGradient id="density"><stop offset="0" stop-color="{color(0)}"/>'
        f'<stop offset="1" stop-color="{color(1)}"/></linearGradient></defs>',
        f'<rect x="{margin_x + 80}" y="{height - 53}" width="150" height="10" '
        'fill="url(#density)" stroke="#b8c4d1" stroke-width="0.5"/>',
        f'<text x="{margin_x + 237}" y="{height - 40}" fill="#526170" '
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
    parser.add_argument("--title", default="Full-domain MBB · compliance optimization")
    args = parser.parse_args()
    render(args.vtu, args.output, args.title)


if __name__ == "__main__":
    main()

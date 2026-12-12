#!/usr/bin/env python3
"""Render the matched 512x256 filtered GCMMA/MMA heat optimization fields."""

import argparse
import base64
import csv
import html
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools.render_beso_quality_screen import density_png, read_density


def render(root, output, gcmma_run, mma_run):
    root = Path(root)
    methods = [
        ("GCMMA", gcmma_run),
        ("MMA", mma_run),
    ]
    gcmma_summary = json.loads(
        (root / gcmma_run / gcmma_run / (gcmma_run + ".optimization.json"))
        .read_text()
    )
    update_count = gcmma_summary["iterations"]
    width, height = 1120, 490
    panel_w, panel_h, margin, gap = 520, 410, 28, 24
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" '
        f'height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="#f2f5f9"/>',
        '<text x="28" y="28" font-family="Arial,sans-serif" '
        'font-size="20" font-weight="700" fill="#1d2b3a">',
        f'512×256 2D heat · matched filtered GCMMA and MMA · '
        f'{update_count} updates</text>',
        '<text x="28" y="50" font-family="Arial,sans-serif" '
        f'font-size="12" fill="#526170">{update_count} updates · Q1 · '
        'assembled CG-Jacobi · two-field density filter · target volume 0.4</text>',
    ]
    for index, (label, run_id) in enumerate(methods):
        run = root / run_id / run_id
        prefix = run / run_id
        summary = json.loads(Path(str(prefix) + ".optimization.json").read_text())
        with Path(str(prefix) + ".csv").open(newline="") as stream:
            history = list(csv.DictReader(stream))
        field = read_density(Path(str(prefix) + ".vtu"), 512, 256)
        x = margin + index * (panel_w + gap)
        y = 70
        svg.extend([
            f'<rect x="{x}" y="{y}" width="{panel_w}" '
            f'height="{panel_h}" rx="9" fill="#fff" stroke="#d7e0e8"/>',
            f'<text x="{x + 16}" y="{y + 26}" font-family="Arial,sans-serif" '
            f'font-size="16" font-weight="700" fill="#213547">{label}</text>',
            f'<text x="{x + 16}" y="{y + 48}" font-family="Arial,sans-serif" '
            f'font-size="12" fill="#526170">Thermal compliance '
            f'{summary["initial_objective"]:.4f} → '
            f'{summary["final_objective"]:.4f} · volume '
            f'{summary["volume_fraction"]:.4f} · gray '
            f'{float(history[-1]["gray_fraction"]):.3f}</text>',
            f'<rect x="{x + 18}" y="{y + 64}" width="{panel_w - 36}" '
            f'height="{panel_h - 124}" fill="#f8fafc" stroke="#bac6d1"/>',
        ])
        image = base64.b64encode(density_png(field)).decode("ascii")
        image_x = x + 18
        image_width = panel_w - 36
        image_height = image_width // 2
        image_y = y + 64 + (panel_h - 124 - image_height) // 2
        svg.append(
            f'<image x="{image_x}" y="{image_y}" width="{image_width}" '
            f'height="{image_height}" href="data:image/png;base64,{image}" '
            'preserveAspectRatio="none" style="image-rendering:pixelated"/>'
        )
        svg.append(
            f'<text x="{x + 16}" y="{y + panel_h - 24}" '
            'font-family="Arial,sans-serif" font-size="12" fill="#526170">'
            f'{len(history) - 1} updates · final change '
            f'{float(history[-1]["max_design_change"]):.4f} · '
            f'{html.escape(summary["stop_reason"])}</text>'
        )
    svg.append('</svg>')
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("\n".join(svg) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("docs/assets/data"))
    parser.add_argument(
        "--output", type=Path,
        default=Path("docs/assets/data/gcmma-heat-512x256-screen/method-comparison.svg"),
    )
    parser.add_argument("--gcmma-run", default="gcmma-heat-512x256-screen")
    parser.add_argument("--mma-run", default="mma-heat-512x256-gcmma-match")
    args = parser.parse_args()
    render(args.root, args.output, args.gcmma_run, args.mma_run)


if __name__ == "__main__":
    main()

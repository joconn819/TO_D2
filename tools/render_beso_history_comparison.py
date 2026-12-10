#!/usr/bin/env python3
"""Render archived versus corrected BESO sensitivity-history results."""
import argparse
import base64
import html
import importlib.util
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "beso_quality", ROOT / "tools" / "render_beso_quality_screen.py")
QUALITY = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(QUALITY)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    cases = [
        ("64×32 · prior recursive average",
         "docs/assets/data/beso-small-quality-screen/64x32/connected", 64, 32,
         "docs/assets/data/beso-small-quality-screen/64x32/connected/density.vtu",
         "docs/assets/data/beso-small-quality-screen/64x32/connected/history.csv"),
        ("64×32 · previous raw sensitivity",
         "docs/assets/data/beso-history-average/64x32", 64, 32,
         "docs/assets/data/beso-history-average/64x32/density.vtu",
         "docs/assets/data/beso-history-average/64x32/history.csv"),
        ("128×64 · prior recursive average",
         "docs/assets/data/beso-rate-decay/128x64/400-one-swap", 128, 64,
         "docs/assets/data/beso-rate-decay/128x64/400-one-swap/density.vtu",
         "docs/assets/data/beso-rate-decay/128x64/400-one-swap/history.csv"),
        ("128×64 · previous raw sensitivity",
         "docs/assets/data/beso-history-average/128x64", 128, 64,
         "docs/assets/data/beso-history-average/128x64/density.vtu",
         "docs/assets/data/beso-history-average/128x64/history.csv"),
    ]
    width, panel_w, panel_h = 1000, 470, 310
    margin, gap = 20, 20
    height = 60 + 2 * panel_h + gap + margin
    out = ['<svg xmlns="http://www.w3.org/2000/svg" '
           f'width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
           '<rect width="100%" height="100%" fill="#f4f7fa"/>',
           '<text x="20" y="34" font-family="Arial,sans-serif" font-size="20" '
           'font-weight="700" fill="#182f4b">BESO history averaging: matched density fields</text>']
    for index, (title, folder, nx, ny, vtu, history) in enumerate(cases):
        col, row = index % 2, index // 2
        x, y = margin + col * (panel_w + gap), 52 + row * (panel_h + gap)
        field = QUALITY.read_density(ROOT / vtu, nx, ny)
        metrics = QUALITY.topology_metrics(field)
        import csv
        with (ROOT / history).open(newline="") as stream:
            final = list(csv.DictReader(stream))[-1]
        compliance = float(final["compliance"])
        detail = (f"Compliance {compliance:.5f} · perimeter/solid "
                  f"{metrics['perimeter_edges_per_solid_cell']:.3f} · "
                  f"{metrics['four_neighbor_components']} component(s)")
        encoded = base64.b64encode(QUALITY.density_png(field)).decode("ascii")
        out.extend([
            f'<rect x="{x}" y="{y}" width="{panel_w}" height="{panel_h}" '
            'rx="10" fill="#fff" stroke="#d7e0e8"/>',
            f'<text x="{x+14}" y="{y+25}" font-family="Arial,sans-serif" '
            f'font-size="15" font-weight="700" fill="#213547">{html.escape(title)}</text>',
            f'<text x="{x+14}" y="{y+44}" font-family="Arial,sans-serif" '
            f'font-size="11" fill="#526170">{html.escape(detail)}</text>',
            f'<rect x="{x+14}" y="{y+55}" width="{panel_w-28}" height="{panel_h-72}" '
            'fill="#f8fafc" stroke="#bac6d1"/>',
            f'<image x="{x+14}" y="{y+55}" width="{panel_w-28}" '
            f'height="{panel_h-72}" href="data:image/png;base64,{encoded}" '
            'preserveAspectRatio="none" style="image-rendering:pixelated"/>',
        ])
    out.append('</svg>')
    target = ROOT / args.output
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text("\n".join(out) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()

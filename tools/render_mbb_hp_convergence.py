#!/usr/bin/env python3
"""Render the fixed-density half-MBB Q1/Q2 response ladder from manifests."""

import argparse
import html
import json
import math
from pathlib import Path


def render(manifest_dir, output):
    points = {1: [], 2: []}
    directory = Path(manifest_dir)
    manifests = sorted(directory.glob("*.json")) or sorted(directory.rglob("manifest.json"))
    for path in manifests:
        data = json.loads(path.read_text(encoding="utf-8"))
        degree = data["case"]["discretization"]["polynomial_degree"]
        measurement = data["measurements"]
        points[degree].append({
            "dofs": measurement["optimization_dofs"],
            "response": measurement["final_objective"],
            "mesh": data["case"]["mesh"],
        })
    for values in points.values():
        values.sort(key=lambda point: point["mesh"]["nx"])
    all_points = points[1] + points[2]
    if not points[1] or not points[2]:
        raise ValueError("Q1 and Q2 manifests are both required")

    width, height = 1000, 560
    left, right, top, bottom = 100, 950, 55, 465
    log_min = math.log10(min(point["dofs"] for point in all_points))
    log_max = math.log10(max(point["dofs"] for point in all_points))
    y_min = min(point["response"] for point in all_points)
    y_max = max(point["response"] for point in all_points)
    y_pad = max((y_max - y_min) * 0.12, 0.5)
    y_min -= y_pad
    y_max += y_pad

    def xy(point):
        x = left + (math.log10(point["dofs"]) - log_min) / (log_max - log_min) * (right - left)
        y = bottom - (point["response"] - y_min) / (y_max - y_min) * (bottom - top)
        return x, y

    out = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" role="img" aria-labelledby="title desc">',
        '<title id="title">Half-MBB fixed-density Q1 and Q2 response ladder</title>',
        '<desc id="desc">Compliance increases with analysis degrees of freedom for Q1 and Q2; the mesh and polynomial-order effects are not yet converged.</desc>',
        '<rect width="100%" height="100%" fill="#fff"/>',
        '<style>text{font-family:system-ui,sans-serif;fill:#183553}.axis{stroke:#536579;stroke-width:2}.grid{stroke:#d9e1e8;stroke-width:1}.q1{stroke:#2563a6;fill:#2563a6}.q2{stroke:#ba5a18;fill:#ba5a18}.line{fill:none;stroke-width:4}.tick{font-size:16px}.title{font-size:22px;font-weight:700}.legend{font-size:17px}</style>',
        '<text class="title" x="100" y="30">Fixed-density half-MBB compliance</text>',
    ]
    for fraction in (0, .25, .5, .75, 1):
        y = bottom - fraction * (bottom - top)
        value = y_min + fraction * (y_max - y_min)
        out.append(f'<line class="grid" x1="{left}" y1="{y:.1f}" x2="{right}" y2="{y:.1f}"/>')
        out.append(f'<text class="tick" x="{left-12}" y="{y+5:.1f}" text-anchor="end">{value:.0f}</text>')
    for fraction in (0, .25, .5, .75, 1):
        x = left + fraction * (right - left)
        value = 10 ** (log_min + fraction * (log_max - log_min))
        out.append(f'<line class="grid" x1="{x:.1f}" y1="{top}" x2="{x:.1f}" y2="{bottom}"/>')
        out.append(f'<text class="tick" x="{x:.1f}" y="{bottom+28}" text-anchor="middle">{value:,.0f}</text>')
    out += [
        f'<line class="axis" x1="{left}" y1="{bottom}" x2="{right}" y2="{bottom}"/>',
        f'<line class="axis" x1="{left}" y1="{top}" x2="{left}" y2="{bottom}"/>',
        f'<text class="tick" x="{(left+right)/2}" y="{height-22}" text-anchor="middle">Analysis degrees of freedom (log scale)</text>',
        f'<text class="tick" transform="translate(28 {(top+bottom)/2}) rotate(-90)" text-anchor="middle">Compliance</text>',
    ]
    for degree, name in ((1, "Q1"), (2, "Q2")):
        series = points[degree]
        coords = [xy(point) for point in series]
        color = f'q{degree}'
        path_data = " ".join(f'{x:.1f},{y:.1f}' for x, y in coords)
        out.append(f'<polyline class="line {color}" points="{path_data}"/>')
        for point, (x, y) in zip(series, coords):
            nx, ny = point["mesh"]["nx"], point["mesh"]["ny"]
            label = html.escape(f'{nx}×{ny}')
            out.append(f'<circle class="{color}" cx="{x:.1f}" cy="{y:.1f}" r="7"><title>{name}, {label}, {point["dofs"]:,} DoFs, compliance {point["response"]:.6f}</title></circle>')
            out.append(f'<text class="tick" x="{x:.1f}" y="{y-12:.1f}" text-anchor="middle">{label}</text>')
    out += [
        '<line class="q1" x1="790" y1="36" x2="825" y2="36" stroke-width="4"/>',
        '<text class="legend" x="835" y="42">Q1</text>',
        '<line class="q2" x1="880" y1="36" x2="915" y2="36" stroke-width="4"/>',
        '<text class="legend" x="925" y="42">Q2</text>',
        '</svg>',
    ]
    Path(output).write_text("\n".join(out) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest-dir", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    render(args.manifest_dir, args.output)


if __name__ == "__main__":
    main()

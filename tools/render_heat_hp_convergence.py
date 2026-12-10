#!/usr/bin/env python3
"""Render a fixed-density square heat Q1/Q2 response ladder from run manifests."""

import argparse
import html
import json
import math
from pathlib import Path


def render(manifest_dir, output):
    points = {1: [], 2: []}
    for path in Path(manifest_dir).glob("heat-hp-*/manifest.json"):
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

    width, height = 1000, 590
    left, right, top, bottom = 100, 950, 55, 465
    log_min = math.log10(min(point["dofs"] for point in all_points))
    log_max = math.log10(max(point["dofs"] for point in all_points))
    y_min = min(point["response"] for point in all_points)
    y_max = max(point["response"] for point in all_points)
    y_pad = max((y_max - y_min) * 0.12, 0.02)
    y_min -= y_pad
    y_max += y_pad

    def xy(point):
        x = left + (math.log10(point["dofs"]) - log_min) / (log_max - log_min) * (right - left)
        y = bottom - (point["response"] - y_min) / (y_max - y_min) * (bottom - top)
        return x, y

    out = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" role="img" aria-labelledby="title desc">',
        '<title id="title">Square heat fixed-density Q1 and Q2 response ladder</title>',
        '<desc id="desc">Thermal compliance versus analysis degrees of freedom for Q1 and Q2 meshes. The coarsest Q2 point is pre-asymptotic; the two finer equal-DoF pairs differ by about one half to one percent.</desc>',
        '<rect width="100%" height="100%" fill="#fff"/>',
        '<style>text{font-family:system-ui,sans-serif;fill:#183553}.axis{stroke:#536579;stroke-width:2}.grid{stroke:#d9e1e8;stroke-width:1}.q1{stroke:#2563a6;fill:#2563a6}.q2{stroke:#ba5a18;fill:#ba5a18}.line{fill:none;stroke-width:4}.tick{font-size:16px}.title{font-size:22px;font-weight:700}.legend{font-size:17px}.note{font-size:13px;fill:#526170}</style>',
        '<text class="title" x="100" y="30">Fixed-density square heat thermal compliance</text>',
    ]
    for fraction in (0, .25, .5, .75, 1):
        y = bottom - fraction * (bottom - top)
        value = y_min + fraction * (y_max - y_min)
        out.append(f'<line class="grid" x1="{left}" y1="{y:.1f}" x2="{right}" y2="{y:.1f}"/>')
        out.append(f'<text class="tick" x="{left-12}" y="{y+5:.1f}" text-anchor="end">{value:.3f}</text>')
    dof_ticks = sorted({point["dofs"] for point in all_points})
    for value in dof_ticks:
        x = left + (math.log10(value) - log_min) / (log_max - log_min) * (right - left)
        out.append(f'<line class="grid" x1="{x:.1f}" y1="{top}" x2="{x:.1f}" y2="{bottom}"/>')
        out.append(f'<text class="tick" x="{x:.1f}" y="{bottom+28}" text-anchor="middle">{value:,.0f}</text>')
    out += [
        f'<line class="axis" x1="{left}" y1="{bottom}" x2="{right}" y2="{bottom}"/>',
        f'<line class="axis" x1="{left}" y1="{top}" x2="{left}" y2="{bottom}"/>',
        f'<text class="tick" x="{(left+right)/2}" y="{bottom+62}" text-anchor="middle">Analysis degrees of freedom (log scale)</text>',
        f'<text class="tick" transform="translate(28 {(top+bottom)/2}) rotate(-90)" text-anchor="middle">Thermal compliance</text>',
        '<text class="note" x="100" y="570">Unit 1×1 square · unit uniform source · centered 5% isothermal sink · full-density field</text>',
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
            out.append(f'<circle class="{color}" cx="{x:.1f}" cy="{y:.1f}" r="7"><title>{name}, {label}, {point["dofs"]:,} analysis DoFs, thermal compliance {point["response"]:.8f}</title></circle>')
            label_y = y - 13 if degree == 1 else y + 27
            out.append(f'<text class="tick" x="{x:.1f}" y="{label_y:.1f}" text-anchor="middle">{label}</text>')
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

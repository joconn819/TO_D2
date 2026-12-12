#!/usr/bin/env python3
"""Render the fixed-density Q2 rung comparison as a standalone SVG."""

import argparse
import json
from pathlib import Path


def esc(value: object) -> str:
    return (str(value).replace("&", "&amp;").replace("<", "&lt;")
            .replace(">", "&gt;").replace('"', "&quot;"))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("summary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    summary = json.loads(args.summary.read_text(encoding="utf-8"))

    chunks = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1000 440" role="img" aria-labelledby="title desc">',
        '<title id="title">3D fixed-density Q2 h-refinement response comparison</title>',
        '<desc id="desc">Heat and elasticity responses at Q2 16-cube and 32-cube resolution. Both solves use matrix-free CG-Jacobi on CPU Serial.</desc>',
        '<rect width="1000" height="440" rx="20" fill="#f8fafc"/>',
        '<text x="44" y="48" fill="#172b4d" font-family="system-ui,sans-serif" font-size="23" font-weight="700">3D fixed-density Q2 h-refinement</text>',
        '<text x="44" y="77" fill="#64748b" font-family="system-ui,sans-serif" font-size="14">Uniform density 0.4 · matrix-free CG-Jacobi · CPU Serial · sequential 4 GiB cap</text>',
    ]
    panels = (("heat", "Heat · thermal compliance", "#d97706", 105),
              ("elasticity", "Elasticity · compliance", "#147d92", 270))
    for physics, title, color, top in panels:
        result = summary["physics"][physics]
        coarse, fine = result["coarse"], result["fine"]
        y0 = top + 40
        y1 = top + 115
        delta = result["response_change_percent_fine_vs_coarse"]
        chunks.extend([
            f'<text x="44" y="{top}" fill="#172b4d" font-family="system-ui,sans-serif" font-size="17" font-weight="700">{esc(title)}</text>',
            f'<text x="956" y="{top}" text-anchor="end" fill="{color}" font-family="system-ui,sans-serif" font-size="14" font-weight="700">change {delta:+.4f}%</text>',
            f'<line x1="250" y1="{y0}" x2="750" y2="{y1}" stroke="{color}" stroke-width="4"/>',
            f'<circle cx="250" cy="{y0}" r="9" fill="{color}" stroke="#fff" stroke-width="3"/>',
            f'<circle cx="750" cy="{y1}" r="9" fill="{color}" stroke="#fff" stroke-width="3"/>',
            f'<text x="250" y="{y0-19}" text-anchor="middle" fill="#334155" font-family="ui-monospace,monospace" font-size="13">{coarse["response"]:.9f}</text>',
            f'<text x="750" y="{y1-19}" text-anchor="middle" fill="#334155" font-family="ui-monospace,monospace" font-size="13">{fine["response"]:.9f}</text>',
            f'<text x="250" y="{y0+28}" text-anchor="middle" fill="#475569" font-family="system-ui,sans-serif" font-size="13">Q2 · 16³ · {coarse["global_dofs"]:,} DoFs</text>',
            f'<text x="750" y="{y1+28}" text-anchor="middle" fill="#475569" font-family="system-ui,sans-serif" font-size="13">Q2 · 32³ · {fine["global_dofs"]:,} DoFs</text>',
        ])
    chunks.append('</svg>')
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text("\n".join(chunks) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()

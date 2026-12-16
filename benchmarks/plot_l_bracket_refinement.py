#!/usr/bin/env python3
"""Plot conservative L-bracket density refinements and audited peak ratios."""
import argparse
import json
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from compare_l_bracket_stress_2d import read_field
from compare_l_bracket_stress_3d import read_density


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    refined = ROOT / "docs/assets/data/l-bracket-conservative-refinement-20261216"
    old = ROOT / "docs/assets/data/l-bracket-optimized-peaks-20261216"
    old_audit = json.loads((old / "audit.json").read_text())
    panels = [
        (40, 0, read_field(refined / "2d-40", 40),
         json.loads((refined / "2d-40-audit.json").read_text())[0]),
        (80, 0, read_field(refined / "2d-80", 80),
         json.loads((refined / "2d-80-audit.json").read_text())[0]),
        (160, 0, read_field(refined / "2d-160", 160),
         json.loads((refined / "2d-160-audit.json").read_text())[0]),
        (20, 2, read_density(old / "conservative-3d/density.csv", 20, 2), old_audit[-1]),
        (40, 4, read_density(refined / "3d-40/density.csv", 40, 4),
         json.loads((refined / "3d-40-audit.json").read_text())[0]),
    ]
    plt.rcParams["svg.hashsalt"] = "topd2-l-bracket-refinement"
    fig, axes = plt.subplots(2, 3, figsize=(12, 8), layout="constrained")
    for ax, (n, nz, field, audit) in zip(axes.flat, panels):
        image = np.full((n, n), np.nan)
        for j in range(n):
            for i in range(n):
                if (i, j) in field:
                    image[j, i] = field[i, j]
                elif nz and (i, j, 0) in field:
                    image[j, i] = np.mean([field[i, j, k] for k in range(nz)])
        im = ax.imshow(image, origin="lower", extent=(0, 1, 0, 1),
                       vmin=0, vmax=1, cmap="viridis", interpolation="nearest")
        grid = f"{n}²×{nz}, depth average" if nz else f"{n}²"
        ax.set_title(f"{'3D' if nz else '2D'} {grid}\n"
                     f"sampled peak / bound = {audit['peak_over_bound']:.3f}")
        ax.set_xlabel("x")
        ax.set_ylabel("y")
    axes.flat[-1].axis("off")
    axes.flat[-1].text(0, .8, "Fixed budgets\n\n2D: 100 updates each\n"
                       "3D: 100 and 40 updates\n\nStress samples exclude\nsupport and load regions.",
                       transform=axes.flat[-1].transAxes, va="top", fontsize=12)
    fig.colorbar(im, ax=axes, label="Physical density", shrink=.8)
    fig.suptitle("Conservative L-bracket designs · fixed update budgets")
    a.output.parent.mkdir(parents=True, exist_ok=True)
    if a.output.suffix.lower() == ".svg":
        fig.savefig(a.output, dpi=160, metadata={"Date": None})
        text = a.output.read_text()
        a.output.write_text("\n".join(line.rstrip() for line in text.splitlines())+"\n")
    else:
        fig.savefig(a.output, dpi=160)


if __name__ == "__main__":
    main()

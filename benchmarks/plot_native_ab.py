#!/usr/bin/env python3
"""Plot both support sets over the same native design and show feasibility history."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

from multiload_cantilever_reference import read_density_vtu


def plot(directory, output):
    prefix = directory/"elasticity-native-ab-2d"
    case = json.loads(prefix.with_suffix(".json").read_text())
    field = read_density_vtu(prefix.with_suffix(".vtu"), case)
    with prefix.with_suffix(".response-constraints.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    fig = plt.figure(figsize=(10, 6.8), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=[1.05, 1])
    ink, a, b = "#142f42", "#b74523", "#006b78"
    for i, (color, title) in enumerate(((a, "A   Downward load · stress region"),
                                        (b, "B   Lateral load · displacement point"))):
        ax = fig.add_subplot(grid[0, i])
        ax.set_title(title, color=color, loc="left", weight="bold", pad=6)
        ax.imshow(field, origin="lower", extent=[0, 2, 0, 1], vmin=0, vmax=1,
                  interpolation="nearest", cmap="Greys")
        ax.add_patch(Rectangle((0, 0), 2, 1, facecolor="none", edgecolor=ink))
        if i == 0:
            ax.plot([0, 0], [0, 1], lw=5, color=ink)
            ax.add_patch(Rectangle((.5, .25), 1, .5, facecolor="none",
                                   edgecolor=color, lw=2.5, linestyle="--"))
            for y in np.linspace(.25, .75, 3):
                ax.arrow(2.06, y+.07, 0, -.14, color=color, width=.012, head_width=.065)
            for x in np.arange(.625, 1.5, .25):
                ax.scatter([x, x], [.375, .625], c=color, edgecolors="white", s=28)
        else:
            ax.plot([0, 2], [0, 0], lw=5, color=ink)
            ax.scatter([2], [1], color=color, edgecolors="white", s=100, zorder=5)
            for x in np.linspace(.5, 1.5, 4):
                ax.arrow(x-.09, 1.08, .17, 0, color=color, width=.012, head_width=.065)
        ax.set(xlim=(-.08, 2.18), ylim=(-.08, 1.16))
        ax.axis("off")
    chart = fig.add_subplot(grid[1, :])
    for kind, color, label in (("ks_maximum_von_mises_stress", a, "A   KS stress"),
                               ("displacement_magnitude", b, "B   Point displacement")):
        values = [100*float(r["normalized_residual"]) for r in rows if r["type"] == kind]
        chart.plot(values, color=color, label=label, lw=2)
    chart.axhline(0, color=ink, lw=1.)
    chart.axvline(27, color=ink, lw=1, linestyle="--")
    chart.text(28, -13, "First change below 0.01", va="top", color=ink)
    chart.set(xlabel="MMA update", ylabel="Difference from limit (%)", xlim=(0, len(values)-1))
    chart.set_title("Both limits hold at update 80. Positive values mark violations.",
                    loc="left", color=ink, weight="bold", pad=10)
    chart.spines[["top", "right"]].set_visible(False)
    chart.legend(frameon=False, loc="lower right")
    chart.grid(axis="y", alpha=.2)
    fig.savefig(output, dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    plot(args.directory, args.output)

#!/usr/bin/env python3
"""Plot independently scoped stress histories from the 80-update Serial experiments."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np


def plot(directory, output):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11,
                         "text.color": "#1d3545", "axes.labelcolor": "#405669",
                         "xtick.color": "#405669", "ytick.color": "#405669"})
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.1), sharey=True)
    fig.subplots_adjust(left=.085, right=.975, bottom=.19, top=.71, wspace=.12)
    fig.text(.025, .91, "Stress can exceed the limit during optimization",
             fontsize=18, weight="bold")
    fig.text(.026, .835, "Serial  ·  8 × 4 cantilever  ·  KS stress relative to each design’s own upper bound",
             color="#405669")
    for ax, key, title in zip(axes, ("worst", "scoped"),
                              ("Maximum of two loads", "Upper load only")):
        path = directory / f"elasticity-{key}-response-constraints-2d.response-constraints.csv"
        with path.open() as stream:
            rows = [r for r in csv.DictReader(stream) if r["type"] == "ks_maximum_von_mises_stress"]
        x = np.array([int(r["iteration"]) for r in rows])
        y = np.array([100*(float(r["value"])/float(r["upper_bound"])-1) for r in rows])
        if x.tolist() != list(range(81)) or y[-1] > .001:
            raise ValueError("expected the checked 80-update stress trajectory")
        ax.set_title(f"{title}   ·   limit {float(rows[0]['upper_bound']):g}",
                     loc="left", fontsize=12, fontweight="bold", pad=10)
        ax.set(xlim=(0, 80), ylim=(-18, 18), xticks=[0, 20, 40, 60, 80],
               yticks=[-15, -10, -5, 0, 5, 10, 15], xlabel="MMA update")
        ax.yaxis.set_major_formatter(FuncFormatter(lambda a, _: f"{a:g}%"))
        ax.axhspan(0, 18, color="#fff3ed")
        ax.grid(axis="y", color="#d5dfe3", lw=.6)
        ax.axhline(0, color="#536776", lw=1)
        ax.plot(x, y, color="#126871", lw=1.8)
        ax.fill_between(x, 0, y, where=y>0, interpolate=True, color="#d4602c", alpha=.45)
        peak = int(y.argmax())
        ax.plot(x[peak], y[peak], "o", ms=6, color="#ad3b14")
        ax.annotate(f"+{y[peak]:.2f}% at update {peak}", (x[peak], y[peak]),
                    xytext=(9, 2), textcoords="offset points", color="#943813",
                    fontsize=10, weight="bold")
        ax.tick_params(length=0, pad=6)
        ax.spines[:].set_visible(False)
    fig.savefig(output, dpi=155, facecolor="white")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    plot(args.directory, args.output)

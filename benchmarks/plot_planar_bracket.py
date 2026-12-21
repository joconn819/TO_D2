#!/usr/bin/env python3
"""Plot the exact profile and regional stress from the planar bracket audit."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import PathPatch
from matplotlib.path import Path as Curve


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    root = parser.parse_args().archive
    results = json.loads((root/"report.json").read_text())
    profile = json.loads((root/"profile.json").read_text())
    fig, (part, plot) = plt.subplots(1, 2, figsize=(10, 4.4), width_ratios=[1, 1.35],
                                     layout="constrained")
    curves = [Curve(loop["points"], closed=True) for loop in profile["loops"]]
    part.add_patch(PathPatch(Curve.make_compound_path(*curves), fc="#204663", ec="none"))
    part.plot([0, .4], [1, 1], lw=5, color="#1d967f", solid_capstyle="butt")
    part.text(.2, 1.05, "Fixed", ha="center")
    part.annotate("Load", xy=(.975, .4), xytext=(.975, .7), ha="center",
                  arrowprops=dict(arrowstyle="-|>", color="#c44920", lw=2))
    part.set(xlim=(-.08, 1.1), ylim=(-.06, 1.15), aspect="equal")
    part.axis("off")
    for key, name, color, marker in (("q1", "Q1 grid", "#204663", "o"),
                                     ("p1", "P1 triangles", "#c44920", "s")):
        plot.plot(range(4), [row["regional_response"]["value"] for row in results[key]],
                  marker=marker, label=name, color=color, lw=2)
    plot.axhline(results["upper_bound"], color="#1d806d", ls="--")
    plot.text(.05, 140, "Design bound 32.72", color="#1d806d")
    plot.set(xticks=range(4), xticklabels=["1×", "2×", "4×", "8×"],
             xlabel="Nominal linear refinement", ylabel="Regional von Mises KS",
             ylim=(0, 3200))
    plot.legend(frameon=False, loc="upper left")
    plot.grid(axis="y", alpha=.2)
    plot.spines[["top", "right"]].set_visible(False)
    fig.savefig(root/"refinement.png", dpi=160)


if __name__ == "__main__":
    main()

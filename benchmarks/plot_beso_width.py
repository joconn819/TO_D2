#!/usr/bin/env python3
"""Cross-check ridge widths with SciPy and draw the paired physical masks."""
import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import numpy as np
from scipy.ndimage import distance_transform_edt, maximum_filter, minimum_filter

from check_beso_width import measure


def cross_check(mask, label, measured):
    exterior = label == "exterior"
    field = np.pad(mask, 1) if exterior else mask
    d = distance_transform_edt(field)
    maxima = (d == maximum_filter(d, 3, mode="nearest")) & (d > minimum_filter(d, 3, mode="nearest"))
    widths = 2*d[maxima]-1
    expected = [measured[k+"_cell_units"] for k in ("p10", "median", "p90")]
    if len(widths) != measured["sample_count"] or not np.allclose(
            np.percentile(widths, [10, 50, 90]), expected, atol=1e-10, rtol=0):
        raise ValueError(f"independent {label} ridge quantiles disagree")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5))
    ink = "#14364b"
    fig.subplots_adjust(top=.856, bottom=.080, left=.036, right=.964, hspace=.45, wspace=.09)
    fig.suptitle("Connected BESO at equal solid volume", x=.04, y=.977, ha="left",
                 fontsize=19, fontweight="bold", color=ink)
    fig.text(.04, .909, "Each row keeps the same number of cells and the full 0.2 m traction patch.",
             color=ink, fontsize=12)
    for i, grid in enumerate(("128x64-clipped", "192x96")):
        for j, suffix in enumerate(("baseline", "width-penalty-0004")):
            name = f"beso-width-control-{grid}-{suffix}"
            metrics = measure(args.folder, name)
            mask = np.asarray(json.loads((args.folder/f"{name}.profile.json").read_text())["mask"])
            for label in ("internal", "exterior"):
                cross_check(mask, label, metrics[label])
            ax = axes[i, j]
            color = ink if j == 0 else "#006f68"
            ax.imshow(mask, origin="lower", interpolation="nearest",
                      cmap=ListedColormap(["#eff3f5", color]))
            ax.set_axis_off()
            ax.set_title(f"{mask.shape[1]} × {mask.shape[0]}   ·   " +
                         ("Baseline" if j == 0 else "Width penalty"), fontweight="bold",
                         color=color, fontsize=13, loc="left")
            ax.text(0, -.103, f"Compliance {metrics['solid']:.4f}      p90 width " +
                    f"{metrics['internal']['p90_cell_units']:.1f} / {metrics['exterior']['p90_cell_units']:.1f} cells",
                    fontsize=11, color=ink, transform=ax.transAxes)
    fig.text(.04, .013, "Width uses the distance to internal voids alone / to both internal and exterior voids.",
             fontsize=10.5, color=ink)
    fig.savefig(args.output, dpi=155, bbox_inches="tight", pad_inches=.18)


if __name__ == "__main__":
    main()

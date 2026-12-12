#!/usr/bin/env python3
"""Plot equal-DoF Q1/Q2 response differences for the 32-cube rung."""

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("summary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    summary = json.loads(args.summary.read_text(encoding="utf-8"))

    colors = {"heat": "#d97706", "elasticity": "#147d92"}
    labels = {"heat": "Heat · thermal compliance", "elasticity": "Elasticity · compliance"}
    positions = {"heat": 1, "elasticity": 0}
    fig, ax = plt.subplots(figsize=(9.2, 3.6), constrained_layout=True)
    ax.axvline(0.0, color="#64748b", linewidth=1.0, zorder=1)
    for physics in ("heat", "elasticity"):
        result = summary["physics"][physics]
        y = positions[physics]
        delta = result["signed_response_difference_percent_q2_vs_q1"]
        color = colors[physics]
        ax.plot([0.0, delta], [y, y], color=color, linewidth=2.2, zorder=2)
        ax.scatter([0.0], [y], s=70, marker="o", color="#334155", zorder=3,
                   label="Q1 baseline" if physics == "heat" else None)
        ax.scatter([delta], [y], s=78, marker="s", color=color, zorder=4,
                   label="Q2" if physics == "heat" else None)
        q1 = result["q1"]["response"]
        q2 = result["q2"]["response"]
        ax.annotate(f"{delta:+.3f}%", (delta, y), xytext=(8, 7),
                    textcoords="offset points", color=color, fontsize=10,
                    fontweight="bold")
        ax.text(0.99, y - 0.28,
                f"Q1 {q1:.6f}   ·   Q2 {q2:.6f}",
                transform=ax.get_yaxis_transform(), ha="right", va="center",
                color="#334155", fontsize=9)

    ax.set_yticks([1, 0], [labels["heat"], labels["elasticity"]])
    ax.set_xlim(-0.08, 0.70)
    ax.set_ylim(-0.38, 1.34)
    ax.set_xlabel("Q2 response difference from Q1 (%)")
    ax.set_title("3D fixed-density responses at equal global DoFs",
                 loc="left", fontsize=14, fontweight="bold", color="#172b4d")
    ax.grid(axis="x", color="#e2e8f0", linewidth=0.8)
    ax.set_axisbelow(True)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_color("#94a3b8")
    ax.tick_params(axis="y", length=0, pad=12, labelcolor="#172b4d")
    ax.tick_params(axis="x", colors="#475569")
    ax.legend(loc="upper right", frameon=False, ncol=2)
    fig.text(0.01, 0.01,
             "Q1: 32³ · Q2: 16³ · uniform density 0.4 · matrix-free CG-Jacobi",
             color="#64748b", fontsize=8.5)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=180, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()

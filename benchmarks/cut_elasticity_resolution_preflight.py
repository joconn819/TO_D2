#!/usr/bin/env python3
"""Count active Q1 displacement DoFs before a sampled cut-elasticity solve."""
import argparse
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT/"docs/assets/data/implicit-elasticity-cut-preconditioning/resolution-173x153"
CENTERS = ((.08, -.06), (.093125, -.05214285714285715), (.10625, -.04035714285714285))
LIMIT = 12000


def count_dofs(samples):
    """Count shared vector Q1 vertices of cells with an interior corner."""
    if np.any(samples == 0):
        raise ValueError("zero-valued nodes require explicit contact classification")
    active = np.minimum.reduce([samples[:-1, :-1], samples[1:, :-1],
                                samples[:-1, 1:], samples[1:, 1:]]) < 0
    vertices = np.zeros(samples.shape, dtype=bool)
    for j in (0, 1):
        for i in (0, 1):
            vertices[j:j+active.shape[0], i:i+active.shape[1]] |= active
    return int(2*vertices.sum())


def ellipse(nx, ny, center):
    x, y = np.meshgrid(np.linspace(-1.2, 1.2, nx), np.linspace(-1.1, 1.1, ny))
    return np.sqrt(((x-center[0])/.72)**2+((y-center[1])/.48)**2)-1


def run():
    archived = []
    proposed = []
    for i, center in enumerate(CENTERS):
        samples = np.loadtxt(ARCHIVE/f"levelsets/p{i}.csv", delimiter=",")
        count = count_dofs(samples)
        if count != count_dofs(ellipse(173, 153, center)):
            raise ValueError("analytic placement differs from archived nodal classification")
        archived.append(count)
        count = count_dofs(ellipse(192, 192, center))
        proposed.append(dict(placement=f"p{i}", displacement_dofs=count,
                             exceeds_guard=count > LIMIT))
    return dict(guard=LIMIT, archived_173x153_dofs=archived, proposed_192x192=proposed,
                solve_executed=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(), indent=2)+"\n")

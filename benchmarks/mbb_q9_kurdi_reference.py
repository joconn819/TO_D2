#!/usr/bin/env python3
"""Independent Q9 half-MBB continuation study inspired by Kurdi (2015)."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from mbb_q2_oc_reference import (make_mesh, oc_update, physical_compliance_gradient,
                                 solve_design)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    nx, ny = 78, 26
    mesh = make_mesh(nx, ny, 3., 1.)
    density = np.full(nx*ny, .5)
    history, stages = [], []
    for penalty in (2., 2.3):
        for iteration in range(1, 81):
            compliance, energy, residual = solve_design(density, mesh, penalty, 1e-5)
            gradient = physical_compliance_gradient(density, energy, penalty, 1e-5)
            updated = oc_update(density, gradient, .5)
            change = float(np.max(np.abs(updated-density)))
            history.append(dict(penalty=penalty, iteration=iteration,
                                compliance=compliance, volume=float(density.mean()),
                                residual=residual, change=change))
            density = updated
        compliance, _, residual = solve_design(density, mesh, penalty, 1e-5)
        stages.append(dict(penalty=penalty, compliance=compliance,
                           volume=float(density.mean()), residual=residual))
    if max(r["residual"] for r in history+stages) > 1e-8:
        raise ValueError("residual gate failed")
    if max(abs(r["volume"]-.5) for r in history+stages) > 1e-8:
        raise ValueError("volume gate failed")
    with (args.output_dir/"history.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(history[0]))
        writer.writeheader()
        writer.writerows(history)
    np.savetxt(args.output_dir/"density.csv", density.reshape(ny, nx), delimiter=",")
    result = dict(stages=stages, maximum_residual=max(r["residual"] for r in history+stages),
                  published_q9_compliance=197.2, design_cells=[nx, ny],
                  optimizer="OC with 0.2 move limit", filter="identity",
                  note="80 updates at each penalty; restart from the first field")
    (args.output_dir/"summary.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

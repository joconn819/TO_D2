#!/usr/bin/env python3
"""Compare realized quality of matched small classical NAND designs."""

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import sys
import tarfile

import numpy as np
from scipy.ndimage import label
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from density_input import read_vtu_density
from planar_profile import trace_boundary_loops
from multiload_cantilever_reference import solve_load_case
from trust_region_heat import HeatProblem

ARCHIVE = ROOT / "docs/assets/data/classical-solid-quality-20261224"
CLASSICAL = ROOT / "docs/assets/data/classical-nand-20261223/runs.tar.gz"


def heat_solid(mask):
    ny, nx = mask.shape
    problem = HeatProblem(nx)
    cells = problem.cells
    entries = mask.ravel()[:, None, None] * problem.unit
    rows, cols = np.broadcast_arrays(cells[:, :, None], cells[:, None, :])
    matrix = coo_matrix((entries.ravel(), (rows.ravel(), cols.ravel())),
                        shape=(problem.load.size,)*2).tocsr()
    rhs = np.zeros_like(problem.load)
    np.add.at(rhs, cells[mask.ravel()], 1./ny**2/4)
    right = np.arange((ny+1)*(nx+1)).reshape(ny+1, nx+1)[:, -1]
    rhs[right[:-1]] += .5/ny/2
    rhs[right[1:]] += .5/ny/2
    free = np.intersect1d(problem.free, np.flatnonzero(matrix.diagonal() > 0))
    temperature = np.zeros_like(rhs)
    temperature[free] = spsolve(matrix[free][:, free], rhs[free])
    residual = matrix @ temperature - rhs
    left = np.arange(ny+1)*(nx+1)
    return dict(compliance=float(rhs @ temperature),
        relative_free_residual=float(np.linalg.norm(residual[free])/np.linalg.norm(rhs[free])),
        relative_heat_imbalance=float(abs(residual[left].sum()+rhs.sum())/rhs.sum()),
        total_heat_input=float(rhs.sum()))


def evaluate(physics, nx, density, threshold):
    ny = nx//2
    original = density >= threshold
    mask = original.copy()
    mask[:, 0] = True
    if physics == "heat":
        mask[:, -1] = True
    else:
        for j in range(ny):
            if (j+1)/ny > .4 and j/ny < .6:
                mask[j, -1] = True
    added = int(np.count_nonzero(mask & ~original))
    labels, count = label(mask)
    anchors = set(labels[:, 0]) | set(labels[mask[:, -1], -1])
    if len(anchors) != 1:
        return dict(status="rejected", reason="disconnected attachments",
                    attachment_cells_added=added)
    kept = labels == next(iter(anchors))
    removed = int(np.count_nonzero(mask & ~kept))
    try:
        trace_boundary_loops(kept.tolist())
    except ValueError as error:
        return dict(status="rejected", reason=str(error), attachment_cells_added=added)
    if physics == "heat":
        result = heat_solid(kept)
        balance = result["relative_heat_imbalance"]
    else:
        case = json.loads((ROOT/"cases/elasticity-domain-regions-2d.json").read_text())
        case["mesh"].update(nx=nx, ny=ny)
        result = solve_load_case(case, case["load"], np.ones_like(density), solid_mask=kept)
        balance = result["relative_vertical_force_imbalance"]
    if max(result["relative_free_residual"], balance) > 1e-8:
        raise ArithmeticError(f"solid equilibrium failed: {result}")
    return dict(status="valid", volume_fraction=float(kept.mean()),
        attachment_cells_added=added, isolated_cells_removed=removed, **result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    args = parser.parse_args()
    records = {}
    with tarfile.open(CLASSICAL, "r:gz") as archive:
        for physics in ("heat", "elasticity"):
            for nx in (8, 16):
                for method in ("slsqp", "trust-constr", "mma"):
                    name = f"{physics}-{method}-{nx}"
                    if method == "mma":
                        prefix = args.archive / "native" / name
                        grid = read_vtu_density(prefix.with_suffix(".vtu"))
                        density = np.asarray(grid.density)
                        summary = json.loads(prefix.with_suffix(".optimization.json").read_text())
                        objective = summary["final_objective"]
                    else:
                        with archive.extractfile(name+".design.csv") as stream:
                            rows = list(csv.DictReader(io.TextIOWrapper(stream)))
                        density = np.array([float(r["physical_density"]) for r in rows]).reshape(nx//2, nx)
                        with archive.extractfile(name+".optimization.json") as stream:
                            summary = json.load(stream)
                        objective = summary["final_compliance"]
                    if density.shape != (nx//2, nx):
                        raise ValueError(f"unexpected density shape for {name}")
                    records[name] = dict(density_compliance=objective,
                        density_volume_fraction=float(density.mean()),
                        density_sha256=hashlib.sha256(density.astype("<f8").tobytes()).hexdigest(),
                        thresholds={str(t): evaluate(physics, nx, density, t)
                                    for t in (.2, .3, .4, .5, .6)})
    output = args.archive / "solid-quality.json"
    output.write_text(json.dumps(records, indent=2)+"\n")
    print(json.dumps(records, indent=2))


if __name__ == "__main__":
    main()

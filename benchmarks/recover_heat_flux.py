#!/usr/bin/env python3
"""Conservative face-flux reconstruction on a rectangular Q1 heat grid.

The reconstruction minimizes the Euclidean change in integrated face fluxes
subject to cell heat balance and insulated boundaries. It uses an independent
Q1 temperature solve. The x-min sink is the only open boundary.
"""

import argparse
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from density_input import read_vtu_density

spec = importlib.util.spec_from_file_location(
    "heat_reference", ROOT / "benchmarks/heat-two-hotspot-reference.py")
reference = importlib.util.module_from_spec(spec)
spec.loader.exec_module(reference)


def recover(case, density, include_faces=False):
    if case["load"].get("boundary_fluxes") or case["load"].get("cases"):
        raise ValueError("recovery supports one volumetric load and x-min sinks")
    state = reference.solve(case, density, sparse=True, include_state=True)
    temperature = state["temperature"]
    ny, nx = density.shape
    width, height = state["physical_dimensions"]
    hx, hy = width / nx, height / ny
    opt = case["optimization"]
    floor = opt.get("minimum_conductivity_ratio", 0.001)
    penalty = opt.get("penalty", 3.0)
    conductivity = case["material"]["thermal_conductivity"] * (
        floor + (1 - floor) * density**penalty)
    xraw = np.zeros((ny, nx + 1))
    yraw = np.zeros((ny + 1, nx))
    source = np.zeros((ny, nx))
    regions = reference.source_regions(case["load"])
    for j in range(ny):
        for i in range(nx):
            t = temperature[j:j+2, i:i+2]
            k = conductivity[j, i]
            # Midpoint integration is exact for the linear face-normal gradient.
            left = -k * (t[1, 1] - t[1, 0] + t[0, 1] - t[0, 0]) / (2 * hx) * hy
            right = left
            bottom = -k * (t[1, 1] - t[0, 1] + t[1, 0] - t[0, 0]) / (2 * hy) * hx
            top = bottom
            xraw[j, i] += left * (1 if i == 0 else 0.5)
            xraw[j, i+1] += right * (1 if i == nx-1 else 0.5)
            yraw[j, i] += bottom * (1 if j == 0 else 0.5)
            yraw[j+1, i] += top * (1 if j == ny-1 else 0.5)
            for r in reference.GAUSS:
                for s in reference.GAUSS:
                    x, y = (i+r)/nx, (j+s)/ny
                    value = case["load"]["heat_source"]
                    for region in regions:
                        if (region["x"][0] <= x <= region["x"][1] and
                                region["y"][0] <= y <= region["y"][1]):
                            value += region["intensity"]
                    source[j, i] += value * hx * hy / 4

    # Number free faces. All exterior faces other than sink faces are fixed zero.
    xids = np.full(xraw.shape, -1, dtype=int)
    yids = np.full(yraw.shape, -1, dtype=int)
    sink_rows = set()
    for sink in reference.sink_intervals(case["load"]):
        sink_rows.update(reference.selected_sink_rows(sink, ny))
    count = 0
    for j in range(ny):
        for i in range(nx + 1):
            if 0 < i < nx or (i == 0 and j in sink_rows):
                xids[j, i] = count
                count += 1
    for j in range(1, ny):
        for i in range(nx):
            yids[j, i] = count
            count += 1
    rows, cols, signs = [], [], []
    for j in range(ny):
        for i in range(nx):
            for index, sign in ((xids[j, i], -1), (xids[j, i+1], 1),
                                (yids[j, i], -1), (yids[j+1, i], 1)):
                if index >= 0:
                    rows.append(j * nx + i)
                    cols.append(index)
                    signs.append(sign)
    incidence = coo_matrix((signs, (rows, cols)), shape=(nx*ny, count)).tocsr()
    raw = np.zeros(count)
    raw[xids[xids >= 0]] = xraw[xids >= 0]
    raw[yids[yids >= 0]] = yraw[yids >= 0]
    imbalance = source.ravel() - incidence @ raw
    correction = incidence.T @ spsolve(incidence @ incidence.T, imbalance)
    flux = raw + correction
    residual = incidence @ flux - source.ravel()
    sink_rate = -sum(flux[xids[j, 0]] for j in sink_rows)
    result = {
        "mesh": [nx, ny],
        "generated_heat": float(source.sum()),
        "recovered_sink_rate": float(sink_rate),
        "weak_reaction": state["sink_heat_rate"],
        "raw_sink_rate": float(-sum(xraw[j, 0] for j in sink_rows)),
        "max_raw_cell_imbalance": float(np.max(np.abs(imbalance))),
        "max_recovered_cell_imbalance": float(np.max(np.abs(residual))),
        "flux_correction_l2": float(np.linalg.norm(correction)),
        "relative_global_imbalance": float(abs(sink_rate-source.sum()) /
                                          max(1, abs(source.sum()))),
    }
    if include_faces:
        xflux = np.zeros_like(xraw)
        yflux = np.zeros_like(yraw)
        xflux[xids >= 0] = flux[xids[xids >= 0]]
        yflux[yids >= 0] = flux[yids[yids >= 0]]
        return result, xflux, yflux
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("--density", type=Path)
    args = parser.parse_args()
    case = json.loads(args.case.read_text())
    nx, ny = case["mesh"]["nx"], case["mesh"]["ny"]
    density = (np.asarray(read_vtu_density(args.density).density) if args.density else
               np.ones((ny, nx)))
    result = recover(case, density)
    if (result["max_recovered_cell_imbalance"] > 1e-9 or
            result["relative_global_imbalance"] > 1e-9):
        raise ArithmeticError("flux balance check failed")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

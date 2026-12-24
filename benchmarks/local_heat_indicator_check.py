#!/usr/bin/env python3
"""Compare the bounded heat indicator to a nested Q1 energy difference."""
import argparse
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.stats import spearmanr


def solve(k, width, height, source):
    ny, nx = k.shape
    dx, dy = width / nx, height / ny
    points = (0.5 - 0.5 / np.sqrt(3), 0.5 + 0.5 / np.sqrt(3))
    ke = np.zeros((4, 4))
    for x in points:
        for y in points:
            grad = np.array([[-(1-y)/dx, -(1-x)/dy],
                             [(1-y)/dx, -x/dy],
                             [-y/dx, (1-x)/dy], [y/dx, x/dy]])
            ke += grad @ grad.T * dx * dy / 4
    rows, cols, values = [], [], []
    rhs = np.zeros((ny+1, nx+1))
    for j in range(ny):
        for i in range(nx):
            n = j*(nx+1)+i
            ids = [n, n+1, n+nx+1, n+nx+2]
            rows.extend(np.repeat(ids, 4))
            cols.extend(np.tile(ids, 4))
            values.extend((k[j, i]*ke).ravel())
            rhs.ravel()[ids] += source*dx*dy/4
    size = (nx+1)*(ny+1)
    matrix = coo_matrix((values, (rows, cols)), shape=(size, size)).tocsr()
    free = np.arange(size).reshape(ny+1, nx+1)[:, 1:].ravel()
    u = np.zeros(size)
    u[free] = spsolve(matrix[free][:, free], rhs.ravel()[free])
    return u.reshape(ny+1, nx+1), float(rhs.ravel() @ u), ke


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=Path, required=True)
    parser.add_argument("--design", type=Path, required=True)
    parser.add_argument("--executable", type=Path, required=True)
    args = parser.parse_args()
    import csv
    case = json.loads(args.case.read_text())
    mesh, material = case["mesh"], case["material"]
    with args.design.open() as stream:
        design = [float(r["design_value"]) for r in csv.DictReader(stream)]
    request = dict(mesh, **material, source=case["load"]["source"], design=design,
                   filter_radius=case["optimization"]["filter_radius"], policy="adaptive")
    with tempfile.NamedTemporaryFile(mode="w", suffix=".json") as stream:
        json.dump(request, stream)
        stream.flush()
        native = json.loads(subprocess.check_output(
            [str(args.executable.resolve()), "--local-heat-transfer", stream.name], text=True))
    rho = np.array(native["physical_density"]).reshape(mesh["ny"], mesh["nx"])
    k = material["void_conductivity"] + (material["conductivity"] -
        material["void_conductivity"])*rho**3
    width, height, source = mesh["width"], mesh["height"], request["source"]
    coarse, compliance, _ = solve(k, width, height, source)
    fine, fine_compliance, ke = solve(np.repeat(np.repeat(k, 2, axis=0), 2, axis=1),
                                      width, height, source)
    ny, nx = k.shape
    dx, dy = width/nx, height/ny
    h = np.hypot(dx, dy)
    flux = np.empty((ny, nx, 2))
    flux[:, :, 0] = k*(coarse[:-1, 1:]+coarse[1:, 1:]-
                         coarse[:-1, :-1]-coarse[1:, :-1])/(2*dx)
    flux[:, :, 1] = k*(coarse[1:, :-1]+coarse[1:, 1:]-
                         coarse[:-1, :-1]-coarse[:-1, 1:])/(2*dy)
    eta = np.full((ny, nx), h*h*dx*dy*source**2)
    jump = .5*h*dy*np.diff(flux[:, :, 0], axis=1)**2
    eta[:, :-1] += jump
    eta[:, 1:] += jump
    jump = .5*h*dx*np.diff(flux[:, :, 1], axis=0)**2
    eta[:-1, :] += jump
    eta[1:, :] += jump
    # Bilinear prolongation onto the uniformly refined grid.
    prolong = np.empty_like(fine)
    prolong[::2, ::2] = coarse
    prolong[::2, 1::2] = (coarse[:, :-1]+coarse[:, 1:])/2
    prolong[1::2, ::2] = (coarse[:-1, :]+coarse[1:, :])/2
    prolong[1::2, 1::2] = (coarse[:-1, :-1]+coarse[1:, :-1]+
                              coarse[:-1, 1:]+coarse[1:, 1:])/4
    error = fine-prolong
    energy = np.zeros((ny, nx))
    for j in range(2*ny):
        for i in range(2*nx):
            v = error[j:j+2, i:i+2].ravel()
            energy[j//2, i//2] += k[j//2, i//2]*(v @ ke @ v)
    selected = native["selected_parents"]
    total = float(energy.sum())
    def score(candidate):
        top = np.argsort(-candidate.ravel(), kind="stable")[:len(selected)]
        return dict(rank_correlation=float(spearmanr(candidate.ravel(), energy.ravel()).statistic),
                    selected_energy_fraction=float(energy.ravel()[top].sum()/total))

    # Compare coefficient weighted residual variants against the same energy error.
    variants = {}
    for name, face_weight in (
        ("arithmetic", lambda a, b: 2/(a+b)),
        ("harmonic", lambda a, b: .5*(1/a+1/b))):
        weighted = h*h*dx*dy*source**2/k
        jump = .5*h*dy*np.diff(flux[:, :, 0], axis=1)**2 * face_weight(k[:, :-1], k[:, 1:])
        weighted[:, :-1] += jump
        weighted[:, 1:] += jump
        jump = .5*h*dx*np.diff(flux[:, :, 1], axis=0)**2 * face_weight(k[:-1, :], k[1:, :])
        weighted[:-1, :] += jump
        weighted[1:, :] += jump
        variants[name] = score(weighted)
        if name == "arithmetic":
            weighted_arithmetic = weighted.copy()
            weighted_selected = np.argsort(-weighted.ravel(), kind="stable")[:len(selected)].tolist()
    request["policy"] = "adaptive_weighted"
    with tempfile.NamedTemporaryFile(mode="w", suffix=".json") as stream:
        json.dump(request, stream)
        stream.flush()
        weighted_native = json.loads(subprocess.check_output(
            [str(args.executable.resolve()), "--local-heat-transfer", stream.name], text=True))
    native_selected = weighted_native["selected_parents"]
    tolerance = 1e-10 * max(float(weighted_arithmetic.max()), np.finfo(float).tiny)
    if (len(native_selected) != len(weighted_selected) or
            abs(float(weighted_arithmetic.ravel()[native_selected].sum() -
                      weighted_arithmetic.ravel()[weighted_selected].sum())) > tolerance):
        raise ValueError("native weighted ranking differs from independent calculation")
    result = dict(coarse_compliance=compliance, fine_compliance=fine_compliance,
                  selected_parents=selected, energy_error_squared=total,
                  weighted_selected_parents=weighted_selected,
                  weighted_native_compliance=weighted_native["compliance"],
                  compliance_difference=fine_compliance-compliance,
                  indicator_sum=float(eta.sum()),
                  rank_correlation=float(spearmanr(eta.ravel(), energy.ravel()).statistic),
                  selected_energy_fraction=float(energy.ravel()[selected].sum()/total),
                  selected_parent_fraction=len(selected)/(nx*ny),
                  weighted_variants=variants,
                  parent_indicator=eta.ravel().tolist(), parent_energy_error=energy.ravel().tolist())
    if not np.isclose(total, fine_compliance-compliance, rtol=1e-7, atol=1e-12):
        raise ValueError("nested energy identity failed")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

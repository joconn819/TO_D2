#!/usr/bin/env python3
"""Check traction jump rankings against a nested plane strain Q1 solve."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.stats import spearmanr

from displacement_constraint_reference import _unit_element_stiffness, _element_dofs


def solve(modulus, width, height, poisson, traction):
    ny, nx = modulus.shape
    dx, dy = width/nx, height/ny
    ke = _unit_element_stiffness(dx, dy, poisson)
    rows, cols, values = [], [], []
    rhs = np.zeros(2*(nx+1)*(ny+1))
    for j in range(ny):
        for i in range(nx):
            ids = _element_dofs(i, j, nx)
            rows.extend(np.repeat(ids, 8))
            cols.extend(np.tile(ids, 8))
            values.extend((modulus[j, i]*ke).ravel())
            if i == nx-1:
                rhs[ids[[3, 5]]] += traction*dy/2
    matrix = coo_matrix((values, (rows, cols)), shape=(len(rhs), len(rhs))).tocsr()
    free = np.arange(len(rhs)).reshape(ny+1, nx+1, 2)[:, 1:, :].ravel()
    u = np.zeros(len(rhs))
    u[free] = spsolve(matrix[free][:, free], rhs[free])
    return u.reshape(ny+1, nx+1, 2), float(rhs @ u), ke


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=Path, required=True)
    parser.add_argument("--design", type=Path, required=True)
    parser.add_argument("--executable", type=Path, required=True)
    args = parser.parse_args()
    case = json.loads(args.case.read_text())
    mesh, material = case["mesh"], case["material"]
    with args.design.open() as stream:
        design = [float(r["design_value"]) for r in csv.DictReader(stream)]
    request = dict(mesh, **material, vertical_traction=case["load"]["vertical_traction"],
                   design=design, filter_radius=case["optimization"]["filter_radius"],
                   policy="adaptive")
    with tempfile.NamedTemporaryFile(mode="w", suffix=".json") as stream:
        json.dump(request, stream)
        stream.flush()
        native = json.loads(subprocess.check_output(
            [str(args.executable.resolve()), "--local-elasticity-transfer", stream.name], text=True))
    ny, nx = mesh["ny"], mesh["nx"]
    rho = np.array(native["physical_density"]).reshape(ny, nx)
    modulus = material["void_modulus"] + (material["young_modulus"] -
              material["void_modulus"])*rho**3
    width, height, nu = mesh["width"], mesh["height"], material["poisson_ratio"]
    traction = request["vertical_traction"]
    coarse, compliance, _ = solve(modulus, width, height, nu, traction)
    fine, fine_compliance, ke = solve(np.repeat(np.repeat(modulus, 2, axis=0), 2, axis=1),
                                      width, height, nu, traction)
    dx, dy = width/nx, height/ny
    du_dx = (coarse[:-1, 1:]+coarse[1:, 1:]-coarse[:-1, :-1]-coarse[1:, :-1])/(2*dx)
    du_dy = (coarse[1:, :-1]+coarse[1:, 1:]-coarse[:-1, :-1]-coarse[:-1, 1:])/(2*dy)
    strain = np.stack((du_dx, du_dy), axis=-1)
    strain = (strain + np.swapaxes(strain, -1, -2))/2
    mu = 1/(2*(1+nu))
    lam = nu/((1+nu)*(1-2*nu))
    stress = modulus[:, :, None, None]*(2*mu*strain +
             lam*np.trace(strain, axis1=-2, axis2=-1)[:, :, None, None]*np.eye(2))
    eta = np.zeros((ny, nx))
    h = np.hypot(dx, dy)
    for axis, length, direction in ((1, dy, 0), (0, dx, 1)):
        jump = np.diff(stress[:, :, :, direction], axis=axis)
        term = .5*h*length*np.sum(jump**2, axis=-1)
        if axis == 1:
            eta[:, :-1] += term
            eta[:, 1:] += term
        else:
            eta[:-1, :] += term
            eta[1:, :] += term
    selected = native["selected_parents"]
    ranked = np.argsort(-eta.ravel(), kind="stable")[:len(selected)].tolist()
    tolerance = 1e-10 * max(float(eta.max()), np.finfo(float).tiny)
    if (len(ranked) != len(selected) or
            abs(float(eta.ravel()[ranked].sum() - eta.ravel()[selected].sum())) > tolerance):
        raise ValueError("native traction ranking differs from independent calculation")
    prolong = np.empty_like(fine)
    prolong[::2, ::2] = coarse
    prolong[::2, 1::2] = (coarse[:, :-1]+coarse[:, 1:])/2
    prolong[1::2, ::2] = (coarse[:-1]+coarse[1:])/2
    prolong[1::2, 1::2] = (coarse[:-1, :-1]+coarse[:-1, 1:]+coarse[1:, :-1]+coarse[1:, 1:])/4
    error = fine-prolong
    energy = np.zeros((ny, nx))
    for j in range(2*ny):
        for i in range(2*nx):
            v = error[j:j+2, i:i+2].reshape(4, 2)[[0, 1, 3, 2]].ravel()
            energy[j//2, i//2] += modulus[j//2, i//2]*(v @ ke @ v)
    total = float(energy.sum())
    if not np.isclose(total, fine_compliance-compliance, rtol=1e-7, atol=1e-9):
        raise ValueError("nested energy identity failed")
    print(json.dumps(dict(coarse_compliance=compliance, fine_compliance=fine_compliance,
          energy_error_squared=total, selected_parents=selected,
          rank_correlation=float(spearmanr(eta.ravel(), energy.ravel()).statistic),
          selected_energy_fraction=float(energy.ravel()[selected].sum()/total),
          selected_parent_fraction=len(selected)/(nx*ny),
          parent_indicator=eta.ravel().tolist(), parent_energy_error=energy.ravel().tolist()), indent=2))


if __name__ == "__main__":
    main()

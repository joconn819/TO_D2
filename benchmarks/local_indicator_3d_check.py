#!/usr/bin/env python3
"""Compare 3D local heat or elasticity indicators with nested Q1 energy."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.stats import spearmanr

from elasticity_3d_q1_reference import _CORNERS, _element_stiffness
from heat_volume_to_sink_3d_reference import _element_matrices


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=Path, required=True)
    parser.add_argument("--design", type=Path, required=True)
    parser.add_argument("--executable", type=Path, required=True)
    args = parser.parse_args()
    case = json.loads(args.case.read_text())
    mesh, mat = case["mesh"], case["material"]
    elastic = case["physics"] == "elasticity"
    dim = 3 if elastic else 1
    with args.design.open() as stream:
        design = [float(r["design_value"]) for r in csv.DictReader(stream)]
    load = {"vertical_traction": case["load"]["vertical_traction"]} if elastic else {
        "source": case["load"]["source"]}
    request = dict(mesh, **mat, **load, design=design, policy="adaptive",
                   filter_radius=case["optimization"]["filter_radius"])
    with tempfile.NamedTemporaryFile(mode="w", suffix=".json") as stream:
        json.dump(request, stream)
        stream.flush()
        option = "--local-" + case["physics"] + "-transfer-3d"
        native = json.loads(subprocess.check_output(
            [str(args.executable.resolve()), option, stream.name], text=True))
    nx, ny, nz = (mesh[k] for k in ("nx", "ny", "nz"))
    lengths = np.array([mesh[k] for k in ("width", "height", "depth")])
    rho = np.array(native["physical_density"]).reshape(nz, ny, nx)
    high, low = ((mat["young_modulus"], mat["void_modulus"]) if elastic else
                 (mat["conductivity"], mat["void_conductivity"]))
    coefficient = low + (high-low)*rho**3
    nu = mat.get("poisson_ratio", 0.)
    mu, lam = 1/(2*(1+nu)), nu/((1+nu)*(1-2*nu))

    def solve(coef, spacing):
        z, y, x = coef.shape
        if elastic:
            ke = _element_stiffness(*spacing, nu)
            fe = np.zeros(24)
            # Uniform traction on the x maximum face, vertical component.
            face = _CORNERS[:, 0] == 1
            fe[1::3][face] = load["vertical_traction"]*spacing[1]*spacing[2]/4
        else:
            ke, fe = _element_matrices(tuple(spacing), load["source"])
        rows, cols, values = [], [], []
        size = dim*(x+1)*(y+1)*(z+1)
        rhs = np.zeros(size)
        def dofs(i, j, k):
            nodes = ((k+_CORNERS[:, 2])*(y+1)+j+_CORNERS[:, 1])*(x+1)+i+_CORNERS[:, 0]
            return (dim*nodes[:, None]+np.arange(dim)).ravel()
        for k in range(z):
            for j in range(y):
                for i in range(x):
                    ids = dofs(i, j, k)
                    rows.extend(np.repeat(ids, len(ids)))
                    cols.extend(np.tile(ids, len(ids)))
                    values.extend((coef[k, j, i]*ke).ravel())
                    if not elastic or i == x-1:
                        rhs[ids] += fe
        matrix = coo_matrix((values, (rows, cols)), shape=(size, size)).tocsr()
        free = np.arange(size).reshape(z+1, y+1, x+1, dim)[:, :, 1:, :].ravel()
        u = np.zeros(size)
        u[free] = spsolve(matrix[free][:, free], rhs[free])
        return u.reshape(z+1, y+1, x+1, dim), float(rhs @ u), ke, dofs

    spacing = lengths / [nx, ny, nz]
    coarse, compliance, _, _ = solve(coefficient, spacing)
    fine_coef = coefficient.repeat(2, 0).repeat(2, 1).repeat(2, 2)
    fine, fine_compliance, ke, dofs = solve(fine_coef, spacing/2)
    coords = [np.linspace(0, lengths[a], 2*n+1) for a, n in ((2,nz),(1,ny),(0,nx))]
    zz, yy, xx = np.meshgrid(*coords, indexing="ij")
    interp = RegularGridInterpolator(
        [np.linspace(0, lengths[a], n+1) for a,n in ((2,nz),(1,ny),(0,nx))], coarse)
    error = fine-interp(np.stack((zz, yy, xx), axis=-1))
    energy = np.zeros((nz, ny, nx))
    for k in range(2*nz):
        for j in range(2*ny):
            for i in range(2*nx):
                v = error[k+_CORNERS[:, 2], j+_CORNERS[:, 1], i+_CORNERS[:, 0]].ravel()
                energy[k//2,j//2,i//2] += coefficient[k//2,j//2,i//2]*(v @ ke @ v)
    field = np.empty((nz, ny, nx, dim, 3))
    deriv = (2*_CORNERS-1)/(4*spacing)
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                nodes = coarse[k+_CORNERS[:, 2], j+_CORNERS[:, 1], i+_CORNERS[:, 0]]
                field[k,j,i] = nodes.T @ deriv
    if elastic:
        strain = (field+np.swapaxes(field, -1, -2))/2
        flux = coefficient[..., None, None]*(2*mu*strain +
            lam*np.trace(strain, axis1=-2, axis2=-1)[..., None, None]*np.eye(3))
    else:
        flux = coefficient[..., None, None]*field
    eta = np.zeros((nz, ny, nx))
    weighted = np.zeros_like(eta)
    h = np.linalg.norm(spacing)
    if not elastic:
        eta += h*h*np.prod(spacing)*load["source"]**2
        weighted += h*h*np.prod(spacing)*load["source"]**2/coefficient
    for axis in range(3):
        array_axis = 2-axis
        jump = np.diff(flux[..., axis], axis=array_axis)
        term = .5*h*np.prod(spacing)/spacing[axis]*np.sum(jump**2, axis=-1)
        a, b = [slice(None)]*3, [slice(None)]*3
        a[array_axis], b[array_axis] = slice(None,-1), slice(1,None)
        eta[tuple(a)] += term
        eta[tuple(b)] += term
        if not elastic:
            weighted_term = term * 2/(coefficient[tuple(a)]+coefficient[tuple(b)])
            weighted[tuple(a)] += weighted_term
            weighted[tuple(b)] += weighted_term
    selected = native["selected_parents"]
    ranked = np.argsort(-eta.ravel(), kind="stable")[:len(selected)].tolist()
    tolerance = 1e-10 * max(float(eta.max()), np.finfo(float).tiny)
    if (len(ranked) != len(selected) or
            abs(float(eta.ravel()[ranked].sum() - eta.ravel()[selected].sum())) > tolerance):
        raise ValueError("native ranking differs from independent calculation")
    total = float(energy.sum())
    if not np.isclose(total, fine_compliance-compliance, rtol=1e-7, atol=1e-9):
        raise ValueError("nested energy identity failed")
    result = dict(coarse_compliance=compliance, fine_compliance=fine_compliance,
        energy_error_squared=total, selected_parents=selected,
        rank_correlation=float(spearmanr(eta.ravel(), energy.ravel()).statistic),
        selected_energy_fraction=float(energy.ravel()[selected].sum()/total),
        selected_parent_fraction=len(selected)/energy.size,
        parent_indicator=eta.ravel().tolist(), parent_energy_error=energy.ravel().tolist())
    if not elastic:
        top = np.argsort(-weighted.ravel(), kind="stable")[:len(selected)]
        request["policy"] = "adaptive_weighted"
        with tempfile.NamedTemporaryFile(mode="w", suffix=".json") as stream:
            json.dump(request, stream)
            stream.flush()
            weighted_native = json.loads(subprocess.check_output(
                [str(args.executable.resolve()), option, stream.name], text=True))
        native_top = weighted_native["selected_parents"]
        tolerance = 1e-10 * max(1., float(weighted.max()))
        if (len(native_top) != len(top) or
                abs(float(weighted.ravel()[native_top].sum()-weighted.ravel()[top].sum())) > tolerance):
            raise ValueError(f"native weighted ranking differs: {native_top} vs {top.tolist()}")
        result["weighted_variant"] = dict(
            rank_correlation=float(spearmanr(weighted.ravel(), energy.ravel()).statistic),
            selected_energy_fraction=float(energy.ravel()[top].sum()/total),
            selected_parents=top.tolist(), native_selected_parents=native_top,
            native_compliance=weighted_native["compliance"])
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

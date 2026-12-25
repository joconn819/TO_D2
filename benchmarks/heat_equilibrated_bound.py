#!/usr/bin/env python3
"""Continuum compliance bounds for rectangular heat conduction with a left sink."""
import argparse
from itertools import product
import json
from pathlib import Path
import tempfile

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

from adaptive_optimized_ladder import native, ROOT
from patch_indicator_reference import assemble, operators


def bound(coefficient, width, height, source=1.):
    """Bracket J=integral(k |grad T|²) with an admissible flux correction."""
    ny, nx = coefficient.shape
    if (np.any(~np.isfinite(coefficient)) or np.min(coefficient) <= 0 or
            width <= 0 or height <= 0 or not np.isfinite(source)):
        raise ValueError("invalid heat problem")
    dx, dy = width/nx, height/ny
    ref = assemble(coefficient, False, [width, height], source)
    lower = float(ref["rhs"] @ ref["u"])
    corners, ke, gradients, _ = operators(2, [dx, dy], False)
    dofs = ref["dofs"]
    n = (nx+1)*(ny+1)
    inverse = 1/coefficient.ravel()
    matrix = coo_matrix(((inverse[:, None, None]*ke).ravel(),
                         (np.repeat(dofs, 4, axis=1).ravel(),
                          np.tile(dofs, (1, 4)).ravel())), shape=(n, n)).tocsr()
    rhs = np.zeros(n)
    xs = np.tile(np.arange(nx)*dx, ny)
    points = (.5-.5/np.sqrt(3), .5+.5/np.sqrt(3))
    quadrature = [(a, b, gradients([a, b])) for a, b in product(points, repeat=2)]
    area_weight = dx*dy/4
    for a, _, grad in quadrature:
        qx = source*(xs+a*dx-width)
        # q = q0 + (d_y psi, -d_x psi)
        np.add.at(rhs, dofs.ravel(),
                  (-inverse[:, None]*qx[:, None]*grad[None, :, 1]*area_weight).ravel())
    interior = np.arange(n).reshape(ny+1, nx+1)[1:-1, 1:-1].ravel()
    psi = np.zeros(n)
    if len(interior):
        psi[interior] = spsolve(matrix[interior][:, interior], rhs[interior])
    nodal = psi[dofs]
    upper = baseline = 0.
    for a, _, grad in quadrature:
        qx = source*(xs+a*dx-width)
        deriv = nodal @ grad
        baseline += float(np.sum(inverse*qx*qx)*area_weight)
        upper += float(np.sum(inverse*((qx+deriv[:, 1])**2+deriv[:, 0]**2))*area_weight)
    tol = 1e-9*max(1., baseline)
    if not lower <= upper+tol or not upper <= baseline+tol:
        raise ValueError("complementary energy bracket failed")
    return dict(free_dofs=int(nx*(ny+1)), compliance_lower=lower,
                flux_upper=upper, straight_flux_upper=baseline,
                energy_error_upper=max(0., upper-lower))


def bound_3d(coefficient, lengths, source=1.):
    """Use two components of a zero-boundary vector potential for curl correction."""
    if np.any(~np.isfinite(coefficient)) or np.min(coefficient) <= 0:
        raise ValueError("positive finite coefficients required")
    ref = assemble(coefficient, False, lengths, source)
    lower = float(ref["rhs"] @ ref["u"])
    nz, ny, nx = coefficient.shape
    spacing = np.asarray(lengths)/[nx, ny, nz]
    _, _, gradients, _ = operators(3, spacing, False)
    ids = ref["dofs"]
    n = (nx+1)*(ny+1)*(nz+1)
    vector_ids = np.concatenate((ids, ids+n), axis=1)
    inverse = 1/coefficient.ravel()
    xs = np.tile(np.arange(nx)*spacing[0], ny*nz)
    local = np.zeros((16, 16))
    rhs = np.zeros(2*n)
    quadrature = []
    points = (.5-.5/np.sqrt(3), .5+.5/np.sqrt(3))
    weight = float(np.prod(spacing))/8
    for point in product(points, repeat=3):
        g = gradients(point)
        curl = np.zeros((3, 16))
        curl[0, :8], curl[2, :8] = -g[:, 2], g[:, 0]
        curl[0, 8:], curl[1, 8:] = g[:, 1], -g[:, 0]
        qx = source*(xs+point[0]*spacing[0]-lengths[0])
        quadrature.append((curl, qx))
        local += curl.T @ curl * weight
        np.add.at(rhs, vector_ids.ravel(),
                  (-inverse[:, None]*qx[:, None]*curl[0][None, :]*weight).ravel())
    matrix = coo_matrix(((inverse[:, None, None]*local).ravel(),
                         (np.repeat(vector_ids, 16, axis=1).ravel(),
                          np.tile(vector_ids, (1, 16)).ravel())), shape=(2*n, 2*n)).tocsr()
    interior = np.arange(n).reshape(nz+1, ny+1, nx+1)[1:-1, 1:-1, 1:-1].ravel()
    free = np.concatenate((interior, interior+n))
    potential = np.zeros(2*n)
    if len(free):
        potential[free] = spsolve(matrix[free][:, free], rhs[free])
    values = potential[vector_ids]
    upper = baseline = 0.
    for curl, qx in quadrature:
        flux = values @ curl.T
        flux[:, 0] += qx
        upper += float(np.sum(inverse*np.sum(flux**2, axis=1))*weight)
        baseline += float(np.sum(inverse*qx**2)*weight)
    tol = 1e-9*max(1., baseline)
    if not lower <= upper+tol or not upper <= baseline+tol:
        raise ValueError("3D complementary energy bracket failed")
    return dict(free_dofs=int(nx*(ny+1)*(nz+1)), compliance_lower=lower,
                flux_upper=upper, straight_flux_upper=baseline,
                energy_error_upper=max(0., upper-lower))


def run(executable, directory):
    results = {}
    for row, exact in ((bound(np.ones((3, 4)), 2., 1., 2.), 32./3.),
                       (bound_3d(np.ones((2, 3, 4)), [2., 1., 3.], 2.), 32.)):
        if abs(row["flux_upper"]-exact) > 1e-9*exact:
            raise ValueError("scaled analytic heat bound failed")
    n = 8
    y, x = np.indices((n, n))
    fields = dict(uniform=np.ones((n, n)), layered=np.where(x < n//2, .1, 1.),
                  inclusion=np.where((x >= 4) & (x <= 5) & (y >= 2) & (y <= 5), .03, 1.))
    saved = json.loads((ROOT/"docs/assets/data/adaptive-optimized-ladder-20261224/summary.json").read_text())
    design = saved["heat-8x8-adaptive_patch"]["design"]
    request = dict(nx=n, ny=n, width=1., height=1., roles=[0]*(n*n), design=design,
                   filter_radius=.38, conductivity=1., void_conductivity=.001, source=1.,
                   policy="coarse")
    rho = np.array(native(executable, request, "heat", directory)["physical_density"]).reshape(n, n)
    fields["optimized_density"] = .001+.999*rho**3
    for name, coefficient in fields.items():
        rows = []
        for refinement in (1, 2, 4, 8):
            fine = coefficient.repeat(refinement, axis=0).repeat(refinement, axis=1)
            row = bound(fine, 1., 1.)
            row["refinement"] = refinement
            if rows and (row["compliance_lower"] < rows[-1]["compliance_lower"]-1e-9 or
                         row["flux_upper"] > rows[-1]["flux_upper"]+1e-9):
                raise ValueError("nested bounds failed")
            rows.append(row)
        if name == "uniform":
            exact = 1/3
            if any(abs(r["flux_upper"]-exact) > 1e-10 or r["compliance_lower"] > exact+1e-10
                   for r in rows):
                raise ValueError("uniform analytic solution failed")
        if name == "layered":
            exact = sum((1-a)**3-(1-b)**3 for a, b in ((0., .5),)) / .1 / 3 + .5**3/3
            if any(abs(r["flux_upper"]-exact) > 1e-9 or r["compliance_lower"] > exact+1e-9
                   for r in rows):
                raise ValueError("layered analytic solution failed")
        results[name] = rows
    z, y, x = np.indices((4, 4, 4))
    fields3 = dict(uniform=np.ones((4, 4, 4)), layered=np.where(x < 2, .1, 1.),
                   inclusion=np.where((x == 2) & (y == 1) & (z == 1), .03, 1.))
    # The 3D optimized field is stored in the companion ladder.
    saved3 = json.loads((ROOT/"docs/assets/data/adaptive-optimized-ladder-20261224/summary-3d.json").read_text())
    design3 = saved3["heat-4x4-adaptive_patch"]["design"]
    request3 = dict(nx=4, ny=4, nz=4, width=1., height=1., depth=1., roles=[0]*64,
                    design=design3, filter_radius=.38, conductivity=1.,
                    void_conductivity=.001, source=1., policy="coarse")
    rho3 = np.array(native(executable, request3, "heat", directory)["physical_density"]).reshape(4, 4, 4)
    fields3["optimized_density"] = .001+.999*rho3**3
    for name, coefficient in fields3.items():
        rows = []
        for refinement in (1, 2, 4):
            fine = coefficient
            for axis in range(3):
                fine = fine.repeat(refinement, axis=axis)
            row = bound_3d(fine, [1., 1., 1.])
            row["refinement"] = refinement
            if rows and (row["compliance_lower"] < rows[-1]["compliance_lower"]-1e-9 or
                         row["flux_upper"] > rows[-1]["flux_upper"]+1e-9):
                raise ValueError("3D nested bounds failed")
            rows.append(row)
        if name == "uniform" and any(abs(r["flux_upper"]-1/3) > 1e-10 for r in rows):
            raise ValueError("3D uniform analytic solution failed")
        if name == "layered" and any(abs(r["flux_upper"]-2.958333333333333) > 1e-9 for r in rows):
            raise ValueError("3D layered analytic solution failed")
        results["3d_"+name] = rows
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temporary:
        result = run(args.executable.resolve(), Path(temporary))
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")

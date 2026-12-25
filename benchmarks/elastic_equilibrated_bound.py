#!/usr/bin/env python3
"""Continuum compliance bounds for a rectangular cantilever with tapered end shear."""
import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np
from numpy.polynomial import Polynomial as Poly
from scipy.sparse.linalg import spsolve

from patch_indicator_reference import assemble, operators


def airy_basis(degree, length, height):
    x = Poly([0., 1.])
    y = Poly([0., 1.])
    bx, by = (1-x)**2, y**2*(1-y)**2
    return [(bx*x**i, by*y**j) for i in range(degree+1) for j in range(degree+1)]


def stress_fields(x, y, length, height, basis, dimension):
    """Return admissible base stress and zero-traction Airy stress columns."""
    t = -4*y*(1-y)
    dt = -4*(1-2*y)/height
    shape = (len(x), 3 if dimension == 2 else 6)
    base = np.zeros(shape)
    base[:, 0] = (1-x)*length*dt
    shear = 2 if dimension == 2 else 3
    base[:, shear] = t
    columns = []
    for a, b in basis:
        column = np.zeros(shape)
        column[:, 0] = a(x)*b.deriv(2)(y)/height**2
        column[:, 1] = a.deriv(2)(x)*b(y)/length**2
        column[:, shear] = -a.deriv()(x)*b.deriv()(y)/(length*height)
        columns.append(column)
    return base, np.stack(columns, axis=2)


def check_admissibility():
    length, height = 2., 1.
    basis = airy_basis(2, length, height)
    eps = 1e-6
    for dim in (2, 3):
        shear = 2 if dim == 2 else 3

        def fields(x, y):
            base, columns = stress_fields(np.array(x), np.array(y), length, height, basis, dim)
            return np.concatenate((base[:, :, None], columns), axis=2)

        x, y = [.17, .43, .81], [.23, .62, .74]
        dx = (fields(np.array(x)+eps, y)-fields(np.array(x)-eps, y))/(2*eps*length)
        dy = (fields(x, np.array(y)+eps)-fields(x, np.array(y)-eps))/(2*eps*height)
        if max(np.max(abs(dx[:, 0]+dy[:, shear])),
               np.max(abs(dx[:, shear]+dy[:, 1]))) > 2e-7:
            raise ValueError("stress equilibrium failed")
        right = fields([1., 1.], [.2, .8])
        horizontal = fields([.2, .8], [0., 1.])
        if (np.max(abs(right[:, 0])) > 1e-10 or
                np.max(abs(right[:, shear, 0]+4*np.array([.2, .8])*(1-np.array([.2, .8])))) > 1e-10 or
                np.max(abs(right[:, shear, 1:])) > 1e-10 or
                np.max(abs(horizontal[:, 1])) > 1e-10 or
                np.max(abs(horizontal[:, shear])) > 1e-10):
            raise ValueError("stress traction admissibility failed")


def bound(coef, lengths, degree):
    dim = coef.ndim
    if dim not in (2, 3) or np.any(~np.isfinite(coef)) or np.min(coef) <= 0:
        raise ValueError("positive finite 2D or 3D coefficients required")
    counts = np.array(coef.shape[::-1])
    spacing = np.asarray(lengths)/counts
    length, height = lengths[:2]
    ref = assemble(coef, True, lengths)
    rhs = np.zeros_like(ref["rhs"])
    # Integrate the tapered shear on the right face using 3-point Gauss.
    corners = ref["corners"]
    face_cells = np.arange(coef.size).reshape(coef.shape)[(..., -1)].ravel()
    face_nodes = ref["dofs"][face_cells].reshape(len(face_cells), len(corners), dim)[:, :, 1]
    face_nodes = (face_nodes[:, corners[:, 0] == 1]-1)//dim
    gauss, weights = np.polynomial.legendre.leggauss(3)
    points, weights = (gauss+1)/2, weights/2
    face_corners = corners[corners[:, 0] == 1]
    cell_y = (face_cells//counts[0]) % counts[1]
    for idx in product(range(3), repeat=dim-1):
        p = points[list(idx)]
        w = float(np.prod(weights[list(idx)])*np.prod(spacing[1:]))
        y = (cell_y+p[0])*spacing[1]/height
        traction = -4*y*(1-y)
        shape = np.prod(np.where(face_corners[:, 1:] == 1, p, 1-p), axis=1)
        np.add.at(rhs, (dim*face_nodes+1).ravel(), (traction[:, None]*shape*w).ravel())
    expected = -2*height/3*(lengths[2] if dim == 3 else 1.)
    if abs(rhs[1::dim].sum()-expected) > 1e-10*max(1., abs(expected)):
        raise ValueError("end traction resultant mismatch")
    node_ids = ref["node_ids"]
    fixed = node_ids[(slice(None),)*(dim-1)+(0, slice(None))].ravel()
    free = np.setdiff1d(np.arange(len(rhs)), fixed)
    u = np.zeros_like(rhs)
    u[free] = spsolve(ref["matrix"][free][:, free], rhs[free])
    lower = float(rhs @ u)
    if np.linalg.norm((ref["matrix"] @ u-rhs)[free]) > 1e-8*max(1., np.linalg.norm(rhs)):
        raise ValueError("elastic state residual failed")
    _, _, _, constitutive = operators(dim, spacing, True)
    inverse = np.linalg.inv(constitutive)
    # The stress and correction are independent of z. Integrate 1/k through depth.
    inv = 1/coef if dim == 2 else np.sum(1/coef, axis=0)*spacing[2]
    if dim == 2:
        inv = inv*spacing[0]*spacing[1]
    else:
        inv = inv*spacing[0]*spacing[1]
    ny, nx = inv.shape
    xx, yy = np.meshgrid(np.arange(nx), np.arange(ny))
    xx, yy, inv = xx.ravel(), yy.ravel(), inv.ravel()
    basis = airy_basis(degree, length, height)
    m = len(basis)
    gram, linear, baseline = np.zeros((m, m)), np.zeros(m), 0.
    gp, gw = np.polynomial.legendre.leggauss(degree+6)
    gp, gw = (gp+1)/2, gw/2
    samples = []
    for i, j in product(range(len(gp)), repeat=2):
        x = (xx+gp[i])/nx
        y = (yy+gp[j])/ny
        weight = inv*gw[i]*gw[j]
        base, columns = stress_fields(x, y, length, height, basis, dim)
        gram += np.einsum("b, bsi,st,btj->ij", weight, columns, inverse, columns)
        linear += np.einsum("b, bsi,st,bt->i", weight, columns, inverse, base)
        baseline += float(np.einsum("b,bs,st,bt->", weight, base, inverse, base))
        samples.append((weight, base, columns))
    coeff = np.linalg.solve(gram, -linear)
    upper = 0.
    for weight, base, columns in samples:
        stress = base + columns @ coeff
        upper += float(np.einsum("b,bs,st,bt->", weight, stress, inverse, stress))
    if lower > upper+1e-8*max(1., baseline) or upper > baseline+1e-8*max(1., baseline):
        raise ValueError("elastic complementary bound failed")
    return dict(compliance_lower=lower, stress_upper=upper, base_stress_upper=baseline,
                energy_error_upper=max(0., upper-lower), resultant=expected)


def run():
    check_admissibility()
    results = {}
    for dim in (2, 3):
        shape = (4,)*dim
        indices = np.indices(shape)
        x, y = indices[-1], indices[-2]
        fields = dict(uniform=np.ones(shape), layered=np.where(x < 2, .2, 1.),
                      inclusion=np.where((x == 2) & (y == 1), .08, 1.))
        for name, coef in fields.items():
            rows = []
            for refinement in (1, 2):
                fine = coef
                for axis in range(dim):
                    fine = fine.repeat(refinement, axis=axis)
                previous = float("inf")
                for degree in (0, 1, 2):
                    row = bound(fine, [2., 1.]+([1.] if dim == 3 else []), degree)
                    if row["stress_upper"] > previous+1e-8:
                        raise ValueError("nested Airy upper bound increased")
                    previous = row["stress_upper"]
                    rows.append(dict(refinement=refinement, degree=degree, **row))
            if rows[-1]["compliance_lower"] < rows[0]["compliance_lower"]-1e-8:
                raise ValueError("nested lower bound decreased")
            results[f"{name}_{dim}d"] = rows
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(), indent=2, allow_nan=False)+"\n")

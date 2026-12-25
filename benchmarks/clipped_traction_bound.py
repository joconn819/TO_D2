#!/usr/bin/env python3
"""Complementary-energy bound for rectangular clipped end shear."""
import argparse
from pathlib import Path
import json
from itertools import product
import sys

import numpy as np
from numpy.polynomial import Legendre, Polynomial
from scipy.integrate import quad, quad_vec
from scipy.sparse.linalg import spsolve

from adaptive_optimized_ladder import ROOT
from elastic_equilibrated_bound import stress_fields
from patch_indicator_reference import assemble, operators

sys.path.insert(0, str(ROOT/"realization"))
from density_grid_3d import read_vtu_density_3d


def airy_basis(degree):
    x = Polynomial([0., 1.])
    polynomials = [Legendre.basis(i, domain=[0., 1.]).convert(kind=Polynomial)
                   for i in range(degree+1)]
    return [((1-x)**2*p, x**2*(1-x)**2*q)
            for p in polynomials for q in polynomials]


def kernel(z):
    v = np.clip(z, -1., 1.)
    k = 15/16*(1-v*v)**2
    cdf = .5+15/16*(v-2*v**3/3+v**5/5)
    moment = 15/16*(v**2/2-v**4/2+v**6/6-1/6)
    return k, cdf, moment


def stress(s, y, a, b, c, traction, dimension):
    # s is distance from the loaded face. The smoothing width is c*s.
    za, zb = (y-a)/(c*s), (y-b)/(c*s)
    ka, ca, ma = kernel(za)
    kb, cb, mb = kernel(zb)
    result = np.zeros((len(np.atleast_1d(y)), 3 if dimension == 2 else 6))
    result[:, 0] = traction/c*(ka-kb)
    result[:, 1] = traction*c*(za**2*ka-2*ma-zb**2*kb+2*mb)
    result[:, 2 if dimension == 2 else 3] = traction*(ca-cb-za*ka+zb*kb)
    return result


def check_admissibility():
    a, b, c, traction = .4, .6, .045, -1.
    eps = 1e-6
    for dim in (2, 3):
        shear = 2 if dim == 2 else 3
        for s in (.2, .8, 1.7):
            y = np.array([a-.6*c*s, a+.3*c*s, .5, b-.4*c*s, b+.7*c*s])
            field = lambda distance, yy: stress(distance, yy, a, b, c, traction, dim)
            ds = (field(s+eps, y)-field(s-eps, y))/(2*eps)
            dy = (field(s, y+eps)-field(s, y-eps))/(2*eps)
            if max(np.max(abs(-ds[:, 0]+dy[:, shear])),
                   np.max(abs(-ds[:, shear]+dy[:, 1]))) > 2e-5:
                raise ValueError("clipped stress equilibrium failed")
            sides = field(s, np.array([0., 1.]))
            if np.max(abs(sides[:, [1, shear]])) > 1e-10:
                raise ValueError("clipped stress side traction failed")
            cuts = [0., a-c*s, a+c*s, b-c*s, b+c*s, 1.]
            force = sum(quad(lambda yy: field(s, np.array([yy]))[0, shear], lo, hi)[0]
                        for lo, hi in zip(cuts, cuts[1:]))
            if abs(force-traction*(b-a)) > 1e-10:
                raise ValueError("clipped stress resultant failed")


def lower_bound(coef, lengths, a, b, zrange, traction):
    dim = coef.ndim
    counts = np.array(coef.shape[::-1])
    spacing = np.asarray(lengths)/counts
    ref = assemble(coef, True, lengths)
    rhs = np.zeros_like(ref["rhs"])
    corners = ref["corners"]
    face = corners[:, 0] == 1
    cells = np.arange(coef.size).reshape(coef.shape)[(..., -1)].ravel()
    nodes = ref["dofs"][cells].reshape(len(cells), len(corners), dim)[:, face, 0]//dim
    vector = np.zeros(dim)
    if np.ndim(traction) == 0:
        vector[1] = traction
    else:
        vector = np.asarray(traction, dtype=float)
        if vector.shape != (dim,) or not np.all(np.isfinite(vector)):
            raise ValueError("invalid traction vector")
    face_corners = corners[face]
    intervals = [(a, b)] + ([zrange] if dim == 3 else [])
    for row, cell in enumerate(cells):
        iy = (cell//counts[0]) % counts[1]
        iz = cell//(counts[0]*counts[1]) if dim == 3 else 0
        index = [iy] + ([iz] if dim == 3 else [])
        integrals = []
        for d, (lo, hi) in enumerate(intervals, 1):
            left = index[d-1]*spacing[d]
            l, r = max(left, lo), min(left+spacing[d], hi)
            if r <= l:
                integrals.append(np.zeros(2))
            else:
                mid = ((l+r)/2-left)/spacing[d]
                integrals.append((r-l)*np.array([1-mid, mid]))
        weights = np.ones(len(face_corners))
        for d, values in enumerate(integrals, 1):
            weights *= values[face_corners[:, d]]
        for component in range(dim):
            np.add.at(rhs, dim*nodes[row]+component, weights*vector[component])
    expected = vector*(b-a)*(zrange[1]-zrange[0] if dim == 3 else 1.)
    if np.max(abs(rhs.reshape(-1, dim).sum(axis=0)-expected)) > 1e-12*max(1., np.max(abs(expected))):
        raise ValueError("clipped traction resultant failed")
    fixed = ref["node_ids"][(slice(None),)*(dim-1)+(0, slice(None))].ravel()
    free = np.setdiff1d(np.arange(len(rhs)), fixed)
    u = np.zeros_like(rhs)
    u[free] = spsolve(ref["matrix"][free][:, free], rhs[free])
    residual = np.linalg.norm((ref["matrix"] @ u-rhs)[free])/np.linalg.norm(rhs[free])
    if residual > 1e-8:
        raise ValueError("clipped traction solve residual failed")
    return float(rhs @ u), float(residual), (float(expected[1]) if np.ndim(traction) == 0 else expected)


def bound(coef, lengths, a, b, zrange=None, traction=-1., degree=2):
    dim = coef.ndim
    if dim not in (2, 3) or np.any(~np.isfinite(coef)) or np.min(coef) <= 0:
        raise ValueError("positive finite coefficients required")
    length, height = lengths[:2]
    if not 0 < a < b < height or (dim == 3 and not 0 <= zrange[0] < zrange[1] <= lengths[2]):
        raise ValueError("patch must be interior in y and inside depth")
    # Keep the smoothed load away from the free sides. Overlapping kernels
    # are valid because the two ramp contributions are linear.
    c = .9*min(a/length, (height-b)/length)
    lower, residual, resultant = lower_bound(coef, lengths, a, b, zrange, traction)
    _, _, _, constitutive = operators(dim, np.ones(dim), True)
    inverse = np.linalg.inv(constitutive)
    nz, ny, nx = (1, *coef.shape) if dim == 2 else coef.shape
    if dim == 2:
        inv = 1/coef
    else:
        dz = lengths[2]/nz
        overlap = np.maximum(0., np.minimum((np.arange(nz)+1)*dz, zrange[1]) -
                             np.maximum(np.arange(nz)*dz, zrange[0]))
        inv = np.sum(overlap[:, None, None]/coef, axis=0)
    dx, dy = length/nx, height/ny
    gp, gw = np.polynomial.legendre.leggauss(8)
    basis = airy_basis(degree)
    m = len(basis)
    integrals = np.zeros(1+m+m*m)
    error = 0.
    for ix in range(nx):
        s0, s1 = length-(ix+1)*dx, length-ix*dx
        for iy in range(ny):
            yl, yh = iy*dy, (iy+1)*dy
            weight = inv[iy, ix]
            if weight == 0:
                continue

            def integrate_y(s):
                if s <= 0:
                    return 0.
                cuts = sorted({yl, yh, *(v for edge in (a, b) for sign in (-1, 1)
                                        if yl < (v := edge+sign*c*s) < yh)})
                total = np.zeros(1+m+m*m)
                for lo, hi in zip(cuts, cuts[1:]):
                    y = (lo+hi)/2 + (hi-lo)*gp/2
                    sigma = stress(s, y, a, b, c, traction, dim)
                    _, columns = stress_fields(np.full_like(y, 1-s/length),
                        y/height, length, height, basis, dim)
                    qweight = gw*(hi-lo)/2
                    energy = np.einsum("bi,ij,bj->b", sigma, inverse, sigma)
                    cross = np.einsum("b,bsi,st,bt->i", qweight, columns, inverse, sigma)
                    gram = np.einsum("b,bsi,st,btj->ij", qweight, columns, inverse, columns)
                    total += np.concatenate(([qweight @ energy], cross, gram.ravel()))
                return total*weight

            cuts = sorted({max(0., s0), s1, *((y-edge)/(sign*c)
                          for y in (yl, yh) for edge in (a, b) for sign in (-1, 1)
                          if max(0., s0) < (y-edge)/(sign*c) < s1)})
            for lo, hi in zip(cuts, cuts[1:]):
                value, estimate = quad_vec(integrate_y, lo, hi, epsabs=1e-10, epsrel=1e-10)
                integrals += value
                error += estimate
    baseline = float(integrals[0])
    linear = integrals[1:1+m]
    gram = integrals[1+m:].reshape(m, m)
    correction = np.linalg.solve(gram, -linear)
    upper = float(baseline+2*linear @ correction+correction @ gram @ correction)
    if upper < lower-1e-8*max(1., lower) or error > 1e-6*max(1., upper):
        raise ValueError("complementary bracket or integration accuracy failed")
    if upper > baseline+1e-9*max(1., baseline):
        raise ValueError("Airy correction increased complementary energy")
    return dict(compliance_lower=lower, stress_upper=upper, base_stress_upper=baseline,
                quadrature_error_estimate=error,
                energy_error_upper=upper-lower, residual=residual, resultant=resultant, smoothing_slope=c)


def run(degree):
    check_admissibility()
    results = {}
    for dim in (2, 3):
        shape = (4, 8) if dim == 2 else (3, 4, 8)
        index = np.indices(shape)
        coef = np.where((index[-1] > 3) & (index[-2] == 1), .08, 1.)
        results[f"synthetic_{dim}d"] = bound(coef, [2., 1.]+([1.] if dim == 3 else []),
                                            .4, .6, (.4, .6) if dim == 3 else None, degree=degree)
    path = ROOT/"docs/assets/data/prismatic-cantilever-20261216/prismatic-cantilever-3d-12"
    grid = read_vtu_density_3d(path.with_suffix(".vtu"))
    coef = .001+.999*np.asarray(grid.density)**3
    result = bound(coef, [2., 1., 1.], .4, .6, (.4, .6), degree=degree)
    archived = json.loads(path.with_suffix(".final.reference.json").read_text())["compliance"]
    if abs(result["compliance_lower"]-archived) > 2e-6*archived:
        raise ValueError("archived native-load response mismatch")
    results["prismatic_12_final"] = result
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--degree", type=int, choices=range(7), default=2)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.degree), indent=2, allow_nan=False)+"\n")

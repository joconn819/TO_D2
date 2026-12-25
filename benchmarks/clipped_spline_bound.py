#!/usr/bin/env python3
"""Locally supported Airy stress corrections for clipped cantilever shear."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad_vec
from scipy.interpolate import BSpline
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

from clipped_traction_bound import ROOT, lower_bound, stress
from patch_indicator_reference import operators
from density_grid_3d import read_vtu_density_3d


def splines(length, spans, remove_left, remove_right):
    knots = np.r_[np.zeros(3), np.linspace(0., length, spans+1), np.full(3, length)]
    count = len(knots)-4
    indices = np.arange(count)[remove_left:count-remove_right]
    spline = BSpline(knots, np.eye(count)[:, indices], 3, extrapolate=False)
    return spline, spline.derivative(1), spline.derivative(2)


def airy_columns(x, y, sx, sy, dim):
    x = np.broadcast_to(x, np.shape(y))
    bx, dx, ddx = (f(x) for f in sx)
    by, dy, ddy = (f(y) for f in sy)
    outer = lambda a, b: (a[:, :, None]*b[:, None, :]).reshape(len(y), -1)
    columns = np.zeros((len(y), 3 if dim == 2 else 6, bx.shape[1]*by.shape[1]))
    columns[:, 0] = outer(bx, ddy)
    columns[:, 1] = outer(ddx, by)
    columns[:, 2 if dim == 2 else 3] = -outer(dx, dy)
    return columns


def local_basis(basis, lo, hi):
    """Return the basis functions supported inside one knot interval."""
    midpoint = np.array([(lo+hi)/2])
    active = np.flatnonzero(np.any([abs(f(midpoint)[0]) > 1e-14
                                    for f in basis], axis=0))
    return active, tuple(lambda t, f=f: f(t)[:, active] for f in basis)


def check_spline_admissibility():
    sx, sy = splines(2., 4, 0, 2), splines(1., 4, 2, 2)
    eps = 1e-6
    x, y = np.array([.17, .73, 1.28, 1.81]), np.array([.13, .38, .64, .87])
    for dim in (2, 3):
        shear = 2 if dim == 2 else 3
        field = lambda xx, yy: airy_columns(xx, yy, sx, sy, dim)
        dx = (field(x+eps, y)-field(x-eps, y))/(2*eps)
        dy = (field(x, y+eps)-field(x, y-eps))/(2*eps)
        if max(np.max(abs(dx[:, 0]+dy[:, shear])),
               np.max(abs(dx[:, shear]+dy[:, 1]))) > 2e-5:
            raise ValueError("spline stress equilibrium failed")
        loaded = field(np.full_like(y, 2.), y)
        sides = field(x, np.array([0., 1., 0., 1.]))
        if max(np.max(abs(loaded[:, [0, shear]])),
               np.max(abs(sides[:, [1, shear]]))) > 1e-10:
            raise ValueError("spline stress traction failed")


def bound(coef, lengths, a, b, zrange=None, spans=8, traction=-1.):
    dim = coef.ndim
    if (dim not in (2, 3) or np.any(~np.isfinite(coef)) or np.min(coef) <= 0
            or spans < 2):
        raise ValueError("positive finite coefficients and at least two spans required")
    length, height = lengths[:2]
    if not 0 < a < b < height or (dim == 3 and
            (zrange is None or not 0 <= zrange[0] < zrange[1] <= lengths[2])):
        raise ValueError("patch must be interior in y and inside depth")
    c = .9*min(a/length, (height-b)/length)
    lower, residual, resultant = lower_bound(coef, lengths, a, b, zrange, traction)
    _, _, _, constitutive = operators(dim, np.ones(dim), True)
    inverse = np.linalg.inv(constitutive)
    if dim == 2:
        inv = 1/coef
    else:
        nz = coef.shape[0]
        dz = lengths[2]/nz
        overlap = np.maximum(0., np.minimum((np.arange(nz)+1)*dz, zrange[1]) -
                             np.maximum(np.arange(nz)*dz, zrange[0]))
        inv = np.sum(overlap[:, None, None]/coef, axis=0)
    ny, nx = inv.shape
    sx, sy = splines(length, spans, 0, 2), splines(height, spans, 2, 2)
    m = (spans+1)*(spans-1)
    rows, cols, entries = [], [], []
    cross, baseline = np.zeros(m), 0.
    # Split at both coefficient interfaces and spline knots.
    xs = np.unique(np.r_[np.linspace(0., length, nx+1), np.linspace(0., length, spans+1)])
    ys = np.unique(np.r_[np.linspace(0., height, ny+1), np.linspace(0., height, spans+1)])
    gp, gw = np.polynomial.legendre.leggauss(4)
    for xl, xh in zip(xs, xs[1:]):
        for yl, yh in zip(ys, ys[1:]):
            ix = min(nx-1, int((xl+xh)/2/length*nx))
            iy = min(ny-1, int((yl+yh)/2/height*ny))
            weight = inv[iy, ix]
            if weight == 0:
                continue
            ax, lx = local_basis(sx, xl, xh)
            ay, ly = local_basis(sy, yl, yh)
            indices = (ax[:, None]*sy[0].c.shape[1]+ay[None, :]).ravel()
            # Cubic splines and their derivatives integrate exactly with 4 Gauss points.
            x, y = np.meshgrid((xl+xh)/2+(xh-xl)*gp/2, (yl+yh)/2+(yh-yl)*gp/2)
            w = (gw[:, None]*gw[None, :]).ravel()*weight*(xh-xl)*(yh-yl)/4
            columns = airy_columns(x.ravel(), y.ravel(), lx, ly, dim)
            block = np.einsum("b,bsi,st,btj->ij", w, columns, inverse, columns, optimize=True)
            rows.extend(np.repeat(indices, len(indices)))
            cols.extend(np.tile(indices, len(indices)))
            entries.extend(block.ravel())
    gram = coo_matrix((entries, (rows, cols)), shape=(m, m)).tocsr()
    del rows, cols, entries
    error = 0.
    for xl, xh in zip(xs, xs[1:]):
        for yl, yh in zip(ys, ys[1:]):
            ix = min(nx-1, int((xl+xh)/2/length*nx))
            iy = min(ny-1, int((yl+yh)/2/height*ny))
            weight = inv[iy, ix]
            if weight == 0:
                continue
            ax, lx = local_basis(sx, xl, xh)
            ay, ly = local_basis(sy, yl, yh)
            indices = (ax[:, None]*sy[0].c.shape[1]+ay[None, :]).ravel()

            def integrand(x):
                s = length-x
                if s <= 0:
                    return np.zeros(1+m)
                cuts = sorted({yl, yh, *(v for edge in (a, b) for sign in (-1, 1)
                                        if yl < (v := edge+sign*c*s) < yh)})
                total = np.zeros(1+len(indices))
                # The squared degree-six base stress requires seven points.
                # This also integrates the stress/spline cross term exactly.
                p, w = np.polynomial.legendre.leggauss(7)
                for lo, hi in zip(cuts, cuts[1:]):
                    y = (lo+hi)/2+(hi-lo)*p/2
                    sigma = stress(s, y, a, b, c, traction, dim)
                    columns = airy_columns(np.full_like(y, x), y, lx, ly, dim)
                    weights = w*(hi-lo)/2*weight
                    total[0] += np.einsum("b,bs,st,bt->", weights, sigma, inverse, sigma)
                    total[1:] += np.einsum("b,bsi,st,bt->i", weights, columns, inverse, sigma)
                return total

            cuts = sorted({xl, xh, *(length-(y-edge)/(sign*c)
                           for y in (yl, yh) for edge in (a, b) for sign in (-1, 1)
                           if xl < length-(y-edge)/(sign*c) < xh)})
            for lo, hi in zip(cuts, cuts[1:]):
                value, estimate = quad_vec(integrand, lo, hi, epsabs=1e-9, epsrel=1e-9)
                baseline += value[0]
                cross[indices] += value[1:]
                error += estimate
    correction = spsolve(gram, -cross)
    stationarity = np.linalg.norm(gram @ correction+cross)/max(1., np.linalg.norm(cross))
    upper = float(baseline+2*cross @ correction+correction @ gram @ correction)
    if (stationarity > 1e-9 or error > 1e-6*max(1., upper) or
            upper < lower-1e-8*max(1., lower) or upper > baseline+1e-8*max(1., baseline)):
        raise ValueError("spline complementary bracket failed")
    return dict(compliance_lower=lower, stress_upper=upper, base_stress_upper=float(baseline),
                quadrature_error_estimate=float(error), energy_error_upper=upper-lower,
                residual=residual, resultant=resultant, spans=spans, basis_size=m,
                stationarity=float(stationarity))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spans", type=int, choices=(4, 8, 12, 16, 24, 32), default=8)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    check_spline_admissibility()
    path = ROOT/"docs/assets/data/prismatic-cantilever-20261216/prismatic-cantilever-3d-12.vtu"
    rho = np.asarray(read_vtu_density_3d(path).density)
    result = bound(.001+.999*rho**3, [2., 1., 1.], .4, .6, (.4, .6), args.spans)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()

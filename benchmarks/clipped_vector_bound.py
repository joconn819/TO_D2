#!/usr/bin/env python3
"""Fixed-field stress bound for rectangular vector traction on a box face."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from clipped_traction_bound import ROOT, bound as scalar_bound, lower_bound, stress
from density_grid_3d import read_vtu_density_3d
from patch_indicator_reference import operators


def breaks(length, count, lo, hi, slope, distance):
    values = [*np.linspace(0., length, count+1), lo, hi]
    values.extend(np.clip(edge+sign*slope*distance, 0., length)
                  for edge in (lo, hi) for sign in (-1, 1))
    return np.unique(values)


def quadrature(edges):
    p, w = np.polynomial.legendre.leggauss(7)
    mid = (edges[1:]+edges[:-1])/2
    half = (edges[1:]-edges[:-1])/2
    return (mid[:, None]+half[:, None]*p).ravel(), (half[:, None]*w).ravel()


def equilibrated_stress(distance, y, z, a, b, zrange, cy, cz, t):
    """Voigt stress with zero traction on the free faces."""
    y = np.asarray(y)
    dim = len(t)
    in_y = (y > a) & (y < b)
    in_z = ((z > zrange[0]) & (z < zrange[1])) if dim == 3 else np.ones(len(y), dtype=bool)
    sigma = np.zeros((len(y), 3 if dim == 2 else 6))
    sigma[:, 0] = t[0]*in_y*in_z
    sy = stress(distance, y, a, b, cy, t[1], 2)
    sigma[:, 0] += sy[:, 0]*in_z
    sigma[:, 1] += sy[:, 1]*in_z
    sigma[:, 2 if dim == 2 else 3] += sy[:, 2]*in_z
    if dim == 3:
        sz = stress(distance, z, *zrange, cz, t[2], 2)
        sigma[:, 0] += sz[:, 0]*in_y
        sigma[:, 2] += sz[:, 1]*in_y
        sigma[:, 5] += sz[:, 2]*in_y
    return sigma


def check_admissibility():
    eps, cy, cz = 1e-6, .05, .05
    y = np.array([.345, .405, .49, .598, .655])
    for dim in (2, 3):
        z = np.array([.48, .452, .52, .557, .463]) if dim == 3 else None
        t = [-.5, -1., .25][:dim]
        def field(s, yy, zz):
            return equilibrated_stress(s, yy, zz, .4, .6, (.4, .6), cy, cz, t)
        ds = (field(.8+eps, y, z)-field(.8-eps, y, z))/(2*eps)
        dy = (field(.8, y+eps, z)-field(.8, y-eps, z))/(2*eps)
        if dim == 2:
            divergence = np.column_stack((-ds[:, 0]+dy[:, 2], -ds[:, 2]+dy[:, 1]))
        else:
            dz = (field(.8, y, z+eps)-field(.8, y, z-eps))/(2*eps)
            divergence = np.column_stack((-ds[:, 0]+dy[:, 3]+dz[:, 5],
                -ds[:, 3]+dy[:, 1]+dz[:, 4], -ds[:, 5]+dy[:, 4]+dz[:, 2]))
        if np.max(abs(divergence)) > 2e-5:
            raise ValueError("stress equilibrium check failed")
        face_y = np.array([0., 1.])
        face_z = np.full(2, .5) if dim == 3 else None
        shear = 3 if dim == 3 else 2
        if np.max(abs(field(.8, face_y, face_z)[:, [1, shear]])) > 1e-10:
            raise ValueError("free y traction check failed")
        if dim == 3 and np.max(abs(field(.8, face_z, face_y)[:, [2, 4, 5]])) > 1e-10:
            raise ValueError("free z traction check failed")
        interior = np.array([.3, .5, .7])
        face = field(1e-6, interior, np.full(3, .5) if dim == 3 else None)
        components = [0, shear] + ([5] if dim == 3 else [])
        expected = np.zeros((3, dim))
        expected[1] = t
        if np.max(abs(face[:, components]-expected)) > 1e-10:
            raise ValueError("loaded face traction check failed")


def bound_vector(coef, lengths, a, b, zrange, traction):
    dim = coef.ndim
    t = np.asarray(traction, dtype=float)
    if (dim not in (2, 3) or t.shape != (dim,) or not np.all(np.isfinite(t)) or
            not np.any(t) or np.any(~np.isfinite(coef)) or np.min(coef) <= 0):
        raise ValueError("positive coefficients and nonzero finite traction required")
    length, height = lengths[:2]
    if not 0 < a < b < height or (dim == 3 and
            (zrange is None or not 0 < zrange[0] < zrange[1] < lengths[2])):
        raise ValueError("patch must be interior in transverse coordinates")
    cy = .9*min(a/length, (height-b)/length)
    cz = .9*min(zrange[0]/length, (lengths[2]-zrange[1])/length) if dim == 3 else 0.
    lower, residual, resultant = lower_bound(coef, lengths, a, b, zrange, t)
    inverse = np.linalg.inv(operators(dim, np.ones(dim), True)[3])
    counts = np.array(coef.shape[::-1])
    # Split x wherever a moving smoothing edge crosses a material interface.
    cuts = list(np.linspace(0., length, counts[0]+1))
    transverse = [(height, counts[1], a, b, cy)]
    if dim == 3:
        transverse.append((lengths[2], counts[2], *zrange, cz))
    for size, count, lo, hi, slope in transverse:
        for face in np.linspace(0., size, count+1):
            for edge in (lo, hi):
                for sign in (-1, 1):
                    x = length-(face-edge)/(sign*slope)
                    if 0 < x < length:
                        cuts.append(x)
    cuts = np.unique(cuts)

    def integrand(x):
        distance = length-x
        if distance <= 0:
            return 0.
        y, wy = quadrature(breaks(height, counts[1], a, b, cy, distance))
        if dim == 3:
            z, wz = quadrature(breaks(lengths[2], counts[2], *zrange, cz, distance))
            yy, zz = np.meshgrid(y, z, indexing="ij")
            weights = (wy[:, None]*wz[None, :]).ravel()
            yy, zz = yy.ravel(), zz.ravel()
        else:
            yy, weights = y, wy
            zz = None
        sigma = equilibrated_stress(distance, yy, zz, a, b, zrange, cy, cz, t)
        ix = min(counts[0]-1, int(x/length*counts[0]))
        iy = np.minimum(counts[1]-1, (yy/height*counts[1]).astype(int))
        coefficient = coef[iy, ix] if dim == 2 else coef[
            np.minimum(counts[2]-1, (zz/lengths[2]*counts[2]).astype(int)), iy, ix]
        energy = np.einsum("bi,ij,bj->b", sigma, inverse, sigma)
        return float(weights @ (energy/coefficient))

    upper, error = 0., 0.
    for lo, hi in zip(cuts, cuts[1:]):
        value, estimate = quad(integrand, lo, hi, epsabs=1e-9, epsrel=1e-9)
        upper += value
        error += estimate
    if upper < lower-1e-8*max(1., lower) or error > 1e-6*max(1., upper):
        raise ValueError("numerical energy bracket failed")
    return dict(compliance_lower=lower, stress_upper=upper, quadrature_error_estimate=error,
                free_residual=residual, resultant=resultant.tolist(),
                traction=t.tolist(), dimension=dim)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    check_admissibility()
    path = ROOT/"docs/assets/data/prismatic-cantilever-20261216/prismatic-cantilever-3d-12.vtu"
    rho = np.asarray(read_vtu_density_3d(path).density)
    coef = .001+.999*rho**3
    results = {name: bound_vector(coef, [2., 1., 1.], .4, .6, (.4, .6), t)
               for name, t in (("vertical", [0., -1., 0.]),
                               ("axial", [-.5, 0., 0.]),
                               ("vector", [-.5, -1., .25]))}
    nz, ny, nx = coef.shape
    overlap = lambda n, lo, hi: np.maximum(
        0., np.minimum((np.arange(n)+1)/n, hi)-np.maximum(np.arange(n)/n, lo))
    axial_energy = (.5**2 * np.linalg.inv(operators(3, np.ones(3), True)[3])[0, 0] *
        np.sum(overlap(nz, .4, .6)[:, None, None]*overlap(ny, .4, .6)[None, :, None] *
               (2./nx)/coef))
    if abs(results["axial"]["stress_upper"]-axial_energy) > 1e-9:
        raise ValueError("axial complementary energy mismatch")
    planar = .2+.8*np.linspace(0., 1., 72).reshape(6, 12)
    reference = scalar_bound(planar, [2., 1.], .4, .6, degree=2)
    results["planar_vertical"] = bound_vector(planar, [2., 1.], .4, .6, None, [0., -1.])
    results["planar_vector"] = bound_vector(planar, [2., 1.], .4, .6, None, [-.5, -1.])
    if abs(results["planar_vertical"]["stress_upper"]-reference["base_stress_upper"]) > 1e-8:
        raise ValueError("planar scalar reference mismatch")
    args.output.write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")

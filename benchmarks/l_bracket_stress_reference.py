#!/usr/bin/env python3
"""Independent Q1 stress reference for a true-notch 2D or extruded 3D L-bracket.

The KS response is a volume-normalized log-mean-exp of von Mises stress.
Its value is not an upper bound on the sampled maximum.
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.special import logsumexp


def element_operators(spacing, nu):
    dim = len(spacing)
    corners = np.array([[(i >> a) & 1 for a in range(dim)]
                        for i in range(2 ** dim)])
    if dim == 2:
        d = np.array([[1, nu, 0], [nu, 1, 0],
                      [0, 0, (1 - nu) / 2]]) / (1 - nu ** 2)
    else:
        lam = nu / ((1 + nu) * (1 - 2 * nu))
        mu = 1 / (2 * (1 + nu))
        d = np.zeros((6, 6))
        d[:3, :3] = lam
        d[:3, :3] += 2 * mu * np.eye(3)
        d[3:, 3:] = mu * np.eye(3)
    points = [0.5 - 0.5 / math.sqrt(3), 0.5 + 0.5 / math.sqrt(3)]
    quadrature = np.array([[points[(i >> a) & 1] for a in range(dim)]
                           for i in range(2 ** dim)])
    operators = []
    for point in quadrature:
        grad = np.empty((len(corners), dim))
        for n, corner in enumerate(corners):
            for a in range(dim):
                grad[n, a] = (1 if corner[a] else -1) / spacing[a]
                for b in range(dim):
                    if b != a:
                        grad[n, a] *= point[b] if corner[b] else 1 - point[b]
        b = np.zeros((len(d), len(corners) * dim))
        for n, g in enumerate(grad):
            j = n * dim
            if dim == 2:
                x, y = g
                b[:, j:j+2] = [[x, 0], [0, y], [y, x]]
            else:
                x, y, z = g
                b[:, j:j+3] = [[x, 0, 0], [0, y, 0], [0, 0, z],
                                [y, x, 0], [0, z, y], [z, 0, x]]
        operators.append(b)
    b = np.array(operators)
    weight = float(np.prod(spacing) / len(b))
    stiffness = np.einsum('qai,ab,qbj->ij', b, d, b) * weight
    return corners, quadrature, b, d, stiffness


def von_mises(stress):
    """Return regularized von Mises stress and its Voigt derivative."""
    if stress.shape[-1] == 3:
        x, y, xy = np.moveaxis(stress, -1, 0)
        square = x*x - x*y + y*y + 3*xy*xy
        numerator = np.stack((x-y/2, y-x/2, 3*xy), axis=-1)
    else:
        x, y, z, xy, yz, xz = np.moveaxis(stress, -1, 0)
        square = ((x-y)**2 + (y-z)**2 + (z-x)**2) / 2 + 3*(xy*xy+yz*yz+xz*xz)
        numerator = np.stack(((2*x-y-z)/2, (2*y-x-z)/2, (2*z-x-y)/2,
                              3*xy, 3*yz, 3*xz), axis=-1)
    value = np.sqrt(np.maximum(square, 0) + 1e-24)
    return value, numerator / value[..., None]


def principal_stresses(stress):
    """Sorted three-dimensional principal stresses from Voigt stress.

    Three-component inputs describe plane stress with sigma_zz = 0.
    Six-component inputs use xx, yy, zz, xy, yz, xz ordering.
    """
    stress = np.asarray(stress, dtype=float)
    if stress.shape[-1] == 3:
        xx, yy, xy = np.moveaxis(stress, -1, 0)
        middle = (xx + yy) / 2
        radius = np.hypot((xx - yy) / 2, xy)
        return np.sort(np.stack((middle-radius, np.zeros_like(xx), middle+radius),
                                axis=-1), axis=-1)
    if stress.shape[-1] != 6:
        raise ValueError("stress must have three or six Voigt components")
    xx, yy, zz, xy, yz, xz = np.moveaxis(stress, -1, 0)
    tensor = np.stack((xx, xy, xz, xy, yy, yz, xz, yz, zz), axis=-1)
    return np.linalg.eigvalsh(tensor.reshape(stress.shape[:-1] + (3, 3)))


class LBracket:
    def __init__(self, n, nz=0):
        if n < 20 or n % 20 or nz < 0:
            raise ValueError("n must be a positive multiple of 20 and nz nonnegative")
        self.dim = 3 if nz else 2
        dim = self.dim
        counts = (n, n, nz) if nz else (n, n)
        extent = np.array((1., 1., .2) if nz else (1., 1.))
        spacing = extent / counts
        corners, q, self.b, self.d, self.ke = element_operators(spacing, .25)
        self.origins = np.array([
            (i, j, k) if nz else (i, j)
            for k in range(nz or 1) for j in range(n) for i in range(n)
            if not (i >= 2*n//5 and j >= 2*n//5)], dtype=int)
        origins = self.origins
        nodes = origins[:, None, :] + corners[None, :, :]
        strides = np.cumprod((1,) + tuple(c + 1 for c in counts[:-1]))
        node_ids = nodes @ strides
        used, inverse = np.unique(node_ids, return_inverse=True)
        inverse = inverse.reshape(node_ids.shape)
        self.dofs = (inverse[..., None] * dim + np.arange(dim)).reshape(len(origins), -1)
        size = len(used) * dim
        self.rows = np.repeat(self.dofs, self.dofs.shape[1], axis=1).ravel()
        self.cols = np.tile(self.dofs, (1, self.dofs.shape[1])).ravel()
        coords = np.stack([(used // stride) % (count + 1)
                           for stride, count in zip(strides, counts)], axis=-1)
        coords = coords * spacing
        self.fixed = (np.flatnonzero(np.isclose(coords[:, 1], 1))[:, None] * dim
                      + np.arange(dim)).ravel()
        self.free = np.setdiff1d(np.arange(size), self.fixed)
        self.size = size
        self.force = np.zeros(size)
        # Uniform downward traction over x=[.95,1], y=.4 and all z.
        loaded = ((origins[:, 1] == 2*n//5 - 1) & (origins[:, 0] >= 19*n//20))
        face_nodes = np.flatnonzero(corners[:, 1] == 1)
        face_dofs = self.dofs.reshape(len(origins), -1, dim)[loaded][:, face_nodes, 1]
        np.add.at(self.force, face_dofs.ravel(), -1.0 / face_dofs.size)
        locations = (origins[:, None, :] + q[None, :, :]) * spacing
        x, y = locations[..., 0], locations[..., 1]
        self.sample = ((y < .9) & (np.hypot(x-.4, y-.4) >= .1)
                       & (np.hypot(x-.975, y-.4) >= .1))
        if not np.any(self.sample):
            raise ValueError("empty stress sampling region")

    def evaluate(self, density, ks_parameter=2., measure="von_mises"):
        density = np.asarray(density, dtype=float)
        if density.shape != (len(self.dofs),) or np.any(~np.isfinite(density)) or np.any(density <= 0) or np.any(density > 1):
            raise ValueError("density must contain one value in (0,1] per active cell")
        if not math.isfinite(ks_parameter) or ks_parameter <= 0:
            raise ValueError("KS parameter must be positive")
        floor = 1e-3
        modulus = floor + (1-floor) * density**3
        derivative = 3 * (1-floor) * density**2
        values = (modulus[:, None, None] * self.ke[None, :, :]).ravel()
        matrix = coo_matrix((values, (self.rows, self.cols)),
                            shape=(self.size, self.size)).tocsc()
        factor = splu(matrix[self.free][:, self.free])
        u = np.zeros(self.size)
        u[self.free] = factor.solve(self.force[self.free])
        strain = np.einsum('qai,ci->cqa', self.b, u[self.dofs])
        stress = np.einsum('ab,cqb->cqa', self.d, strain) * modulus[:, None, None]
        if measure == "von_mises":
            vm, vm_gradient = von_mises(stress)
        elif measure in ("maximum_principal", "minimum_principal"):
            if self.dim == 3:
                xx, yy, zz, xy, yz, xz = np.moveaxis(stress, -1, 0)
            else:
                xx, yy, xy = np.moveaxis(stress, -1, 0)
                zz = yz = xz = np.zeros_like(xx)
            tensor = np.stack((xx, xy, xz, xy, yy, yz, xz, yz, zz), axis=-1)
            eigenvalues, eigenvectors = np.linalg.eigh(tensor.reshape(stress.shape[:-1] + (3, 3)))
            index = -1 if measure == "maximum_principal" else 0
            vm = eigenvalues[..., index]
            vector = eigenvectors[..., :, index]
            x, y, z = np.moveaxis(vector, -1, 0)
            vm_gradient = np.stack((x*x, y*y, z*z, 2*x*y, 2*y*z, 2*x*z), axis=-1)
            if self.dim == 2:
                vm_gradient = vm_gradient[..., [0, 1, 3]]
            if measure == "minimum_principal":
                vm, vm_gradient = -vm, -vm_gradient
        else:
            raise ValueError("unsupported stress measure")
        logs = ks_parameter * vm[self.sample]
        normalizer = logsumexp(logs)
        response = (normalizer - math.log(logs.size)) / ks_parameter
        weights = np.zeros_like(vm)
        weights[self.sample] = np.exp(logs-normalizer)
        # The explicit stress derivative and the state derivative use the same weights.
        unit_stress = np.einsum('ab,cqb->cqa', self.d, strain)
        direct = np.einsum('cq,cqa,cqa->c', weights, vm_gradient, unit_stress)
        local_rhs = np.einsum('cq,cqa,ab,qbi,c->ci', weights, vm_gradient,
                              self.d, self.b, modulus)
        rhs = np.zeros(self.size)
        np.add.at(rhs, self.dofs.ravel(), local_rhs.ravel())
        adjoint = np.zeros(self.size)
        adjoint[self.free] = factor.solve(rhs[self.free], trans='T')
        contraction = np.einsum('ci,ij,cj->c', adjoint[self.dofs], self.ke, u[self.dofs])
        gradient = derivative * (direct - contraction)
        residual = matrix @ u - self.force
        compliance_gradient = -derivative * np.einsum(
            'ci,ij,cj->c', u[self.dofs], self.ke, u[self.dofs])
        sign = -1 if measure == "minimum_principal" else 1
        return {
            "ks": float(sign * response),
            ("sampled_minimum" if sign < 0 else "sampled_maximum"):
                float(sign * vm[self.sample].max()),
            "compliance": float(self.force @ u), "active_cells": len(density),
            "sample_count": int(self.sample.sum()), "dofs": self.size,
            "free_residual": float(np.linalg.norm(residual[self.free]) / np.linalg.norm(self.force[self.free])),
            "vertical_force_balance": float(abs(residual[self.fixed[self.fixed % self.dim == 1]].sum() + self.force.sum())),
        }, sign * gradient, compliance_gradient


def run(n, nz):
    model = LBracket(n, nz)
    index = np.arange(len(model.dofs))
    density = .4 + .04 * np.sin(index * .73)
    direction = np.cos(index * .37)
    metrics, gradient, _ = model.evaluate(density)
    step = 1e-6
    plus, _, _ = model.evaluate(density + step * direction)
    minus, _, _ = model.evaluate(density - step * direction)
    finite_difference = (plus["ks"] - minus["ks"]) / (2 * step)
    adjoint = float(gradient @ direction)
    error = abs(finite_difference-adjoint) / max(abs(finite_difference), abs(adjoint), 1e-12)
    return dict(metrics, dimension=model.dim, subdivisions=n, depth_subdivisions=nz,
                ks_parameter=2., difference_step=step, directional_finite_difference=finite_difference,
                directional_adjoint=adjoint, directional_relative_error=error)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=20)
    parser.add_argument("--nz", type=int, default=0)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = run(args.n, args.nz)
    content = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(content)
    print(content, end="")
    if result["directional_relative_error"] > 2e-5 or result["free_residual"] > 1e-8:
        raise SystemExit("stress reference failed its numerical checks")


if __name__ == "__main__":
    main()

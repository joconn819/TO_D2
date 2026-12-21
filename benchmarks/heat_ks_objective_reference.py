#!/usr/bin/env python3
"""Independent Q1 KS temperature reference for unit boxes with a full x-min sink."""
from itertools import product
import math

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.special import logsumexp


def evaluate(counts, density, ks_parameter=2., region_x=(.5, 1.)):
    """Return conservative KS, its density gradient and equilibrium residual.

    Cells and nodes are ordered x-fastest. Unit conductivity and source,
    SIMP p=3, conductivity floor 0.001, and two-point Gauss are used.
    """
    dim = len(counts)
    if dim not in (2, 3) or min(counts) < 1 or ks_parameter <= 0:
        raise ValueError("invalid grid or KS parameter")
    density = np.asarray(density, dtype=float).ravel()
    if density.size != math.prod(counts) or np.any(~np.isfinite(density)) or np.any(
            (density < 0) | (density > 1)):
        raise ValueError("invalid density")
    h = 1 / np.asarray(counts, dtype=float)
    corners = np.array([[(i >> a) & 1 for a in range(dim)] for i in range(2**dim)])
    gauss = (.5-.5/math.sqrt(3), .5+.5/math.sqrt(3))
    shapes, stiffness = [], np.zeros((2**dim, 2**dim))
    weight = float(np.prod(h)/2**dim)
    for point in product(gauss, repeat=dim):
        factors = np.where(corners, point, 1-np.asarray(point))
        shape = np.prod(factors, axis=1)
        grad = np.empty_like(corners, dtype=float)
        for a in range(dim):
            other = [b for b in range(dim) if b != a]
            grad[:, a] = (2*corners[:, a]-1)*np.prod(factors[:, other], axis=1)/h[a]
        stiffness += weight * grad @ grad.T
        shapes.append((point, shape))
    strides = np.cumprod([1] + [n+1 for n in counts[:-1]])
    cells = np.array([p[::-1] for p in product(*(range(n) for n in counts[::-1]))])
    nodes = (cells[:, None, :] + corners) @ strides
    size = math.prod(n+1 for n in counts)
    k = .001 + .999*density**3
    rows = np.repeat(nodes, 2**dim, axis=1).ravel()
    cols = np.tile(nodes, (1, 2**dim)).ravel()
    matrix = coo_matrix(((k[:, None, None]*stiffness).ravel(), (rows, cols)),
                        shape=(size, size)).tocsc()
    rhs = np.zeros(size)
    np.add.at(rhs, nodes.ravel(), np.full(nodes.size, np.prod(h)/2**dim))
    free = np.flatnonzero(np.arange(size) % (counts[0]+1) != 0)
    factor = splu(matrix[free][:, free])
    temperature = np.zeros(size)
    temperature[free] = factor.solve(rhs[free])
    samples, sample_shapes, sample_cells = [], [], []
    for c, cell in enumerate(cells):
        for point, shape in shapes:
            x = (cell[0]+point[0])*h[0]
            if region_x[0] <= x <= region_x[1]:
                samples.append(shape @ temperature[nodes[c]])
                sample_shapes.append(shape)
                sample_cells.append(c)
    samples = np.asarray(samples)
    if not samples.size:
        raise ValueError("empty KS region")
    logs = ks_parameter*samples
    normalizer = logsumexp(logs)
    response = normalizer/ks_parameter
    response_rhs = np.zeros(size)
    for c, shape, w in zip(sample_cells, sample_shapes, np.exp(logs-normalizer)):
        np.add.at(response_rhs, nodes[c], w*shape)
    adjoint = np.zeros(size)
    adjoint[free] = factor.solve(response_rhs[free], trans="T")
    contraction = np.einsum("ci,ij,cj->c", adjoint[nodes], stiffness, temperature[nodes])
    gradient = -3*.999*density**2*contraction
    residual = np.linalg.norm((matrix @ temperature-rhs)[free])/np.linalg.norm(rhs[free])
    return float(response), gradient, float(residual)

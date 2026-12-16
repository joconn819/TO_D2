#!/usr/bin/env python3
"""Bounded Q1 bridge deck adaptation with a passive deck and bottom supports."""
import argparse
import csv
import json
from itertools import product
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import spsolve
from scipy.spatial import cKDTree

from displacement_constraint_reference import _unit_element_stiffness
from elasticity_3d_q1_reference import _CORNERS, _element_stiffness


def run(dim, counts, iterations):
    lengths = np.array([5., 1.] if dim == 2 else [5., 1., 1.])
    spacing = lengths / counts
    cells = list(product(*(range(n) for n in counts[::-1])))
    cells = np.array([p[::-1] for p in cells])
    shape = tuple(counts+1)
    corners = (np.array([[0,0],[1,0],[1,1],[0,1]]) if dim == 2 else _CORNERS)
    ke = (_unit_element_stiffness(*spacing, .3) if dim == 2 else
          _element_stiffness(*spacing, .3))
    nodes = cells[:, None, :] + corners[None, :, :]
    node_ids = np.ravel_multi_index(tuple(nodes[:, :, d] for d in range(dim-1, -1, -1)),
                                    shape[::-1])
    dofs = (dim*node_ids[:, :, None]+np.arange(dim)).reshape(len(cells), -1)
    size = dim*int(np.prod(shape))
    rows = np.repeat(dofs, dofs.shape[1], axis=1).ravel()
    cols = np.tile(dofs, (1, dofs.shape[1])).ravel()
    deck_thickness = .125 if dim == 2 else .25
    deck = (cells[:, -1]+.5)*spacing[-1] >= lengths[-1]-deck_thickness
    design_ids = np.flatnonzero(~deck)
    centers = (cells[design_ids]+.5)*spacing
    radius = .30
    neighbors = cKDTree(centers).sparse_distance_matrix(cKDTree(centers), radius,
                                                        output_type="coo_matrix")
    weights = coo_matrix((radius-neighbors.data, (neighbors.row, neighbors.col)),
                         shape=neighbors.shape).tocsr()
    filt = diags(1/np.asarray(weights.sum(axis=1)).ravel()) @ weights
    volume_gradient = np.asarray(filt.T @ np.ones(len(design_ids))).ravel()/len(design_ids)
    node_grid = np.array(list(product(*(range(n) for n in shape[::-1]))))[:, ::-1]
    xyz = node_grid*spacing
    # Grid aligned support strips approximate 17/440 of the span at each end.
    support_width = .25
    support = ((xyz[:, -1] == 0) &
               ((xyz[:, 0] <= support_width+1e-12) |
                (xyz[:, 0] >= lengths[0]-support_width-1e-12)))
    fixed = (dim*np.flatnonzero(support)[:, None]+np.arange(dim)).ravel()
    free = np.setdiff1d(np.arange(size), fixed)
    force = np.zeros(size)
    top_cells = np.flatnonzero(cells[:, -1] == counts[-1]-1)
    top_corner = corners[:, -1] == 1
    for cell in top_cells:
        ids = dim*node_ids[cell, top_corner]+dim-1
        force[ids] -= 1/(len(top_cells)*sum(top_corner))
    loaded_nodes = np.flatnonzero(force)
    if (abs(force.sum()+1) > 1e-12 or
            not np.allclose(xyz[loaded_nodes//dim, -1], lengths[-1])):
        raise ValueError("bridge load must act only on the top surface")

    def evaluate(x):
        rho = np.ones(len(cells))
        rho[design_ids] = filt @ x
        modulus = .001+.999*rho**3
        matrix = coo_matrix(((modulus[:, None, None]*ke).ravel(), (rows, cols)),
                            shape=(size, size)).tocsr()
        u = np.zeros(size)
        u[free] = spsolve(matrix[free][:, free], force[free])
        ue = u[dofs]
        energy = np.einsum("bi,ij,bj->b", ue, ke, ue)
        gradient = np.asarray(filt.T @ (-3*.999*rho[design_ids]**2*energy[design_ids])).ravel()
        residual = matrix @ u-force
        return (float(force @ u), gradient, float(rho[design_ids].mean()),
                float(np.linalg.norm(residual[free])/np.linalg.norm(force)),
                float(abs(residual[fixed].reshape(-1, dim)[:, -1].sum()+force.sum())),
                rho)

    x = np.full(len(design_ids), .3)
    initial = evaluate(x)
    direction = initial[1]/np.max(np.abs(initial[1]))
    h = 1e-6
    fd = (evaluate(x+h*direction)[0]-evaluate(x-h*direction)[0])/(2*h)
    analytic = initial[1] @ direction
    derivative_error = abs(fd-analytic)/max(abs(fd), abs(analytic), 1e-12)
    if derivative_error > 1e-5:
        raise ValueError(f"gradient check failed: {derivative_error}")
    history = []
    for iteration in range(iterations+1):
        compliance, gradient, volume, residual, balance, rho = evaluate(x)
        if residual > 1e-8 or balance > 1e-8 or volume > .3+1e-8:
            raise ValueError("equilibrium or volume gate failed")
        history.append(dict(iteration=iteration, compliance=compliance, volume=volume,
                            residual=residual, force_imbalance=balance))
        if iteration == iterations:
            break
        lo, hi = 0., 1e12
        for _ in range(100):
            multiplier = (lo+hi)/2
            candidate = np.clip(x*np.sqrt(np.maximum(-gradient/volume_gradient/multiplier, 0)),
                                np.maximum(.001, x-.05), np.minimum(1., x+.05))
            if volume_gradient @ candidate > .3:
                lo = multiplier
            else:
                hi = multiplier
        change = float(np.max(abs(candidate-x)))
        history[-1]["next_change"] = change
        x = candidate
        if change < .01:
            compliance, _, volume, residual, balance, rho = evaluate(x)
            if residual > 1e-8 or balance > 1e-8 or volume > .3+1e-8:
                raise ValueError("final equilibrium or volume gate failed")
            history.append(dict(iteration=iteration+1, compliance=compliance, volume=volume,
                                residual=residual, force_imbalance=balance))
            break
    return dict(dimension=dim, counts=counts.tolist(), lengths=lengths.tolist(),
                support_width=support_width, deck_thickness=deck_thickness,
                filter_radius=radius, volume_target=.3, poisson_ratio=.3,
                minimum_modulus=.001, gradient_relative_error=derivative_error,
                stop_reason="change_tolerance" if len(history)-1 < iterations else "iteration_limit",
                history=history, density=rho.tolist())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dimension", type=int, choices=(2, 3), required=True)
    parser.add_argument("--iterations", type=int, default=60)
    parser.add_argument("--refinement", type=int, choices=(1, 2), default=1)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not 1 <= args.iterations <= 100:
        parser.error("iterations must be between 1 and 100")
    counts = np.array([40, 8] if args.dimension == 2 else [20, 4, 4])*args.refinement
    result = run(args.dimension, counts, args.iterations)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({k:v for k,v in result.items() if k not in ("history", "density")}))


if __name__ == "__main__":
    main()

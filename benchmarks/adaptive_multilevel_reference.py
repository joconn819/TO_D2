#!/usr/bin/env python3
"""Bounded conforming quadtree Q1 reference for hierarchical refinement."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, eye, kron
from scipy.sparse.linalg import spsolve

from patch_indicator_reference import assemble

BASE, DEPTH = 4, 3
N = BASE * 2**DEPTH


def corners(cell):
    x, y, h = cell
    return [(x, y), (x+h, y), (x, y+h), (x+h, y+h)]


def children(cell):
    x, y, h = cell
    h //= 2
    return [(x+i*h, y+j*h, h) for j in range(2) for i in range(2)]


def prolongation(leaves):
    if sum(h*h for _, _, h in leaves) != N*N:
        raise ValueError("incorrect mesh area")
    vertices = set(v for cell in leaves for v in corners(cell))
    hanging = {}
    for x, y, h in leaves:
        for v in vertices:
            a, b = v
            if x < a < x+h and b in (y, y+h):
                hanging[v] = ((x, b), (x+h, b), (a-x)/h)
            elif y < b < y+h and a in (x, x+h):
                hanging[v] = ((a, y), (a, y+h), (b-y)/h)
    independent = sorted(vertices-set(hanging))
    lookup = {v: i for i, v in enumerate(independent)}
    cache = {}

    def expand(v):
        if v not in cache:
            if v in lookup:
                cache[v] = {lookup[v]: 1.}
            else:
                a, b, t = hanging[v]
                result = {}
                for w, scale in ((a, 1-t), (b, t)):
                    for k, value in expand(w).items():
                        result[k] = result.get(k, 0.) + scale*value
                cache[v] = result
        return cache[v]

    # Assign each fine node to a containing leaf. Shared edge interpolants agree.
    rows, cols, values = [], [], []
    assigned = set()
    for cell in leaves:
        x, y, h = cell
        for b in range(y, y+h+1):
            for a in range(x, x+h+1):
                row = b*(N+1)+a
                if row in assigned:
                    continue
                assigned.add(row)
                s, t = (a-x)/h, (b-y)/h
                weights = ((1-s)*(1-t), s*(1-t), (1-s)*t, s*t)
                combined = {}
                for vertex, weight in zip(corners(cell), weights):
                    if weight:
                        for col, value in expand(vertex).items():
                            combined[col] = combined.get(col, 0.)+weight*value
                for col, value in combined.items():
                    rows.append(row)
                    cols.append(col)
                    values.append(value)
    if len(assigned) != (N+1)**2:
        raise ValueError("incomplete mesh")
    P = coo_matrix((values, (rows, cols)), shape=((N+1)**2, len(independent))).tocsr()
    # A conforming Q1 space must reproduce affine fields and xy exactly.
    coordinates = np.array(independent, dtype=float)/N
    x, y = coordinates.T
    fy, fx = np.indices((N+1, N+1), dtype=float)/N
    for coarse, fine in ((np.ones_like(x), np.ones_like(fx)), (x, fx),
                         (y, fy), (x*y, fx*fy)):
        if np.max(np.abs(P @ coarse-fine.ravel())) > 1e-12:
            raise ValueError("invalid hanging-node interpolation")
    return P, independent


def study(coef, elastic):
    fine_coef = np.repeat(np.repeat(coef, 2**DEPTH, axis=0), 2**DEPTH, axis=1)
    ref = assemble(fine_coef, elastic)
    A, f, exact = ref["matrix"], ref["rhs"], ref["u"]
    comp = 2 if elastic else 1
    exact_energy = float(f @ exact)

    def solve(leaves):
        P, vertices = prolongation(leaves)
        if elastic:
            P = kron(P, eye(comp), format="csr")
        free = [comp*i+c for i, (x, _) in enumerate(vertices) if x != 0 for c in range(comp)]
        Q = P[:, free]
        reduced = (Q.T @ A @ Q).tocsr()
        rhs = Q.T @ f
        u = Q @ spsolve(reduced, rhs)
        residual = f-A @ u
        error = float((exact-u) @ (A @ (exact-u)))
        gap = exact_energy-float(f @ u)
        if error < -1e-9 or abs(error-gap) > 2e-7*max(1., exact_energy):
            raise ValueError("nested energy identity failed")
        if np.linalg.norm(Q.T @ residual) > 1e-8*max(1., np.linalg.norm(rhs)):
            raise ValueError("Galerkin residual failed")
        return free, residual, error

    uniform = []
    for depth in range(DEPTH+1):
        h = N//(BASE*2**depth)
        mesh = [(x, y, h) for y in range(0, N, h) for x in range(0, N, h)]
        free, _, error = solve(mesh)
        uniform.append(dict(cells=len(mesh), free_dofs=len(free), energy_error=error))
    h0 = N//BASE
    leaves = [(i*h0, j*h0, h0) for j in range(BASE) for i in range(BASE)]
    levels = []
    previous = float("inf")
    for iteration in range(65):
        free, residual, error = solve(leaves)
        if error > previous+2e-8*max(1., exact_energy):
            raise ValueError("nested energy increased")
        previous = error
        levels.append(dict(step=iteration, cells=len(leaves), free_dofs=len(free),
                           energy_error=error, relative_energy_error=error/exact_energy))
        if all(h == 1 for _, _, h in leaves):
            break
        if iteration == 64:
            raise ValueError("finite refinement budget exhausted")
        scores = []
        for cell in leaves:
            x, y, h = cell
            if h < 2:
                scores.append((-1., cell))
                continue
            # Interior Q1 tent on the next uniform subdivision of this cell.
            nodes, values = [], []
            for b in range(y, y+h+1):
                for a in range(x, x+h+1):
                    weight = max(0., 1-abs(2*(a-x)/h-1))*max(0., 1-abs(2*(b-y)/h-1))
                    if weight:
                        nodes.append(b*(N+1)+a)
                        values.append(weight)
            ids = np.array([comp*n+c for n in nodes for c in range(comp)])
            T = np.kron(np.asarray(values)[:, None], np.eye(comp))
            local_rhs = T.T @ residual[ids]
            local_A = T.T @ (A[ids][:, ids] @ T)
            score = float(local_rhs @ np.linalg.solve(local_A, local_rhs))
            scores.append((score, cell))
        count = max(1, len(leaves)//4)
        selected = {cell for score, cell in sorted(scores, reverse=True)[:count] if score >= 0}
        leaves = [child for cell in leaves for child in
                  (children(cell) if cell in selected else [cell])]
    if abs(levels[-1]["energy_error"]) > 1e-8*max(1., exact_energy):
        raise ValueError("uniform reference not recovered")
    return dict(reference_free_dofs=comp*N*(N+1), reference_compliance=exact_energy,
                uniform=uniform, levels=levels)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    y, x = np.indices((BASE, BASE))
    fields = {"uniform": np.ones((BASE, BASE)),
              "inclusion": np.where((x == 2) & (y == 1), .08, 1.)}
    result = {}
    for name, coef in fields.items():
        for elastic in (False, True):
            key = name+("-elasticity" if elastic else "-heat")
            result[key] = study(coef, elastic)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()

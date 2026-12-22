#!/usr/bin/env python3
"""Independent tensor-product Q2 plane-strain displacement projection."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from density_input import read_vtu_density  # noqa: E402


def basis(t):
    return (np.array([t*(t-1)/2, 1-t*t, t*(t+1)/2]),
            np.array([t-.5, -2*t, t+.5]))


def shape(x, y):
    a, da = basis(x)
    b, db = basis(y)
    return np.kron(b, a), np.kron(b, da), np.kron(db, a)


def solve(case, density):
    mesh, material, opt = case["mesh"], case["material"], case["optimization"]
    nx, ny = mesh["nx"], mesh["ny"]
    hx, hy = mesh["width"]/nx, mesh["height"]/ny
    nu, young = material["poisson_ratio"], material["young_modulus"]
    lam, mu = nu/((1+nu)*(1-2*nu)), 1/(2*(1+nu))
    d = np.array([[lam+2*mu, lam, 0], [lam, lam+2*mu, 0], [0, 0, mu]])
    points, weights = np.polynomial.legendre.leggauss(3)
    unit = np.zeros((18, 18))
    for x, wx in zip(points, weights):
        for y, wy in zip(points, weights):
            _, dx, dy = shape(x, y)
            dx, dy = dx*2/hx, dy*2/hy
            b = np.zeros((3, 18))
            b[0, 0::2], b[1, 1::2] = dx, dy
            b[2, 0::2], b[2, 1::2] = dy, dx
            unit += b.T @ d @ b * (hx*hy/4*wx*wy)
    nodes_x, nodes_y = 2*nx+1, 2*ny+1
    ndof = 2*nodes_x*nodes_y
    def dofs(i, j):
        nodes = [(2*j+v)*nodes_x+2*i+u for v in range(3) for u in range(3)]
        return np.array([2*n+c for n in nodes for c in range(2)])
    rho = np.asarray(density).reshape(ny, nx)
    floor, penalty = opt.get("minimum_stiffness_ratio", .001), opt.get("penalty", 3)
    rows, cols, values = [], [], []
    for j in range(ny):
        for i in range(nx):
            ids = dofs(i, j)
            factor = young*(floor+(1-floor)*rho[j, i]**penalty)
            rows.extend(np.repeat(ids, 18))
            cols.extend(np.tile(ids, 18))
            values.extend((factor*unit).ravel())
    k = coo_matrix((values, (rows, cols)), shape=(ndof, ndof)).tocsr()
    rhs = np.zeros(ndof)
    load = case["load"]
    center, width = load["patch"]["center_y"], load["patch"]["width_y"]
    lo, hi = (center-width/2)*mesh["height"], (center+width/2)*mesh["height"]
    for j in range(ny):
        lower, upper = max(j*hy, lo), min((j+1)*hy, hi)
        if upper <= lower:
            continue
        for t, weight in zip(points, weights):
            y = (lower+upper)/2+t*(upper-lower)/2
            n, _, _ = shape(1, 2*(y-j*hy)/hy-1)
            rhs[dofs(nx-1, j)[1::2]] += (n * load["vertical_traction"] *
                                         weight*(upper-lower)/2)
    fixed = [2*(j*nodes_x)+c for j in range(nodes_y) for c in range(2)]
    free = np.setdiff1d(np.arange(ndof), fixed)
    u = np.zeros(ndof)
    reduced = k[free][:, free]
    u[free] = spsolve(reduced, rhs[free])
    projection = (case["constraints"][0] if case.get("constraints") else
                  case["response"].get("projection") or case["response"]["magnitude"])
    px, py = projection["point"]["x"]*nx, projection["point"]["y"]*ny
    i, j = min(nx-1, int(px)), min(ny-1, int(py))
    n, _, _ = shape(2*(px-i)-1, 2*(py-j)-1)
    if "direction" in projection:
        direction = np.asarray(projection["direction"], dtype=float)
        direction /= np.linalg.norm(direction)
    else:
        direction = n @ u[dofs(i, j)].reshape(-1, 2)
        norm = np.linalg.norm(direction)
        if norm > 0:
            direction /= norm
    response_rhs = np.zeros(ndof)
    response_rhs[dofs(i, j)] += np.outer(n, direction).ravel()
    z = np.zeros(ndof)
    z[free] = spsolve(reduced, response_rhs[free])
    gradient = np.empty((ny, nx))
    for j in range(ny):
        for i in range(nx):
            ids = dofs(i, j)
            derivative = young*(1-floor)*penalty*rho[j, i]**(penalty-1)
            gradient[j, i] = -derivative * (z[ids] @ unit @ u[ids])
    residual = np.linalg.norm((k @ u-rhs)[free])/max(1., np.linalg.norm(rhs[free]))
    return float(response_rhs @ u), gradient, float(residual)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    case = json.loads(args.case.read_text())
    prefix = args.directory / case["name"]
    summary = json.loads(prefix.with_suffix(".optimization.json").read_text())
    grid = read_vtu_density(prefix.with_suffix(".vtu"))
    initial = np.full((grid.ny, grid.nx), case["optimization"]["volume_fraction"])
    results = {}
    for phase, rho in (("initial", initial), ("final", np.asarray(grid.density))):
        value, gradient, residual = solve(case, rho)
        expected = (summary["response_constraints"][0] if case.get("constraints")
                    else summary["objective_response"])[phase]
        error = abs(value-expected)/abs(expected)
        direction = np.random.default_rng(7).normal(size=rho.shape)
        direction /= np.linalg.norm(direction)
        step = 1e-5
        plus = solve(case, rho+step*direction)[0]
        minus = solve(case, rho-step*direction)[0]
        analytic = float(np.sum(gradient*direction))
        fd = (plus-minus)/(2*step)
        derivative_error = abs(analytic-fd)/max(1., abs(fd))
        if error > 2e-6 or residual > 1e-8 or derivative_error > 1e-6:
            raise ValueError(f"{phase} failed: {error}, {residual}, {derivative_error}")
        results[phase] = dict(projection=value, relative_error=error,
                              free_residual=residual, directional_error=derivative_error)
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()

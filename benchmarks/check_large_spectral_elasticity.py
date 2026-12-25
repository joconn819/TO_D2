#!/usr/bin/env python3
"""Independent sparse Q1 and geometric-MG audit of fixed two-field elasticity."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import convolve
from scipy.sparse import coo_matrix, eye, kron
from scipy.sparse.linalg import LinearOperator, cg, splu

from multiload_cantilever_reference import _element_stiffness


def prolongation(nx, ny):
    def linear(n):
        i = np.arange(2*n+1)
        j = i//2
        odd = i % 2 == 1
        return coo_matrix((np.r_[np.where(odd, .5, 1.), np.full(odd.sum(), .5)],
                           (np.r_[i, i[odd]], np.r_[j, j[odd]+1])),
                          shape=(2*n+1, n+1)).tocsr()
    px, py = linear(nx)[1:, 1:], linear(ny)
    return kron(kron(py, px, format="csr"), eye(2), format="csr")


def multigrid(matrix, nx, ny):
    levels = []
    a = matrix.tocsr()
    while nx % 2 == 0 and ny % 2 == 0 and ny > 4:
        p = prolongation(nx//2, ny//2)
        levels.append((a, 1./a.diagonal(), p))
        a = (p.T @ a @ p).tocsr()
        nx, ny = nx//2, ny//2
    coarse = splu(a.tocsc())
    def cycle(level, rhs):
        if level == len(levels):
            return coarse.solve(rhs)
        a, inverse, p = levels[level]
        x = np.zeros_like(rhs)
        for _ in range(2):
            x += .55*inverse*(rhs-a @ x)
        x += p @ cycle(level+1, p.T @ (rhs-a @ x))
        for _ in range(2):
            x += .55*inverse*(rhs-a @ x)
        return x
    return LinearOperator(matrix.shape, matvec=lambda r: cycle(0, r)), len(levels)+1


def state(case, rho):
    if case["physics"] != "elasticity" or case.get("benchmark") != "cantilever":
        raise ValueError("requires 2D cantilever elasticity")
    mesh, opt, mat = case["mesh"], case["optimization"], case["material"]
    nx, ny = mesh["nx"], mesh["ny"]
    dx, dy = mesh["width"]/nx, mesh["height"]/ny
    young, nu = mat["young_modulus"], mat["poisson_ratio"]
    floor, penalty = opt.get("minimum_stiffness_ratio", .001), opt["penalty"]
    unit = _element_stiffness(dx, dy, young, nu)
    i, j = np.meshgrid(np.arange(nx), np.arange(ny))
    n = (j*(nx+1)+i).ravel()
    nodes = np.column_stack((n, n+1, n+nx+1, n+nx+2))
    dofs = (2*nodes[:, :, None]+np.arange(2)).reshape(-1, 8)
    modulus = floor+(1.-floor)*rho.ravel()**penalty
    size = 2*(nx+1)*(ny+1)
    a = coo_matrix(((modulus[:, None, None]*unit).ravel(),
                    (np.repeat(dofs, 8, axis=1).ravel(), np.tile(dofs, (1, 8)).ravel())),
                   shape=(size, size)).tocsr()
    rhs = np.zeros(size)
    patch = case["load"]["patch"]
    low = mesh["height"]*(patch["center_y"]-patch["width_y"]/2)
    high = mesh["height"]*(patch["center_y"]+patch["width_y"]/2)
    traction = case["load"]["vertical_traction"]
    for row in range(ny):
        l, r = max(row*dy, low), min((row+1)*dy, high)
        if r <= l:
            continue
        top = (r-l)*((l+r)/2-row*dy)/dy
        bottom = r-l-top
        rhs[2*(row*(nx+1)+nx)+1] += traction*bottom
        rhs[2*((row+1)*(nx+1)+nx)+1] += traction*top
    free = np.flatnonzero(np.repeat(np.arange((nx+1)*(ny+1)) % (nx+1) != 0, 2))
    af = a[free][:, free].tocsr()
    preconditioner, levels = multigrid(af, nx, ny)
    iterations = 0
    def callback(_):
        nonlocal iterations
        iterations += 1
    uf, info = cg(af, rhs[free], M=preconditioner, rtol=1e-11, atol=0.,
                  maxiter=3000, callback=callback)
    if info:
        raise ValueError(f"independent CG failed: {info}")
    u = np.zeros(size)
    u[free] = uf
    residual = np.linalg.norm((a @ u-rhs)[free])/np.linalg.norm(rhs[free])
    # Sparse matrix application accumulates cancellation on the large grid.
    # Check the recomputed residual independently of CG's recursive residual.
    if residual > 1e-9:
        raise ValueError(f"independent true residual {residual}")
    local = u[dofs]
    energy = np.einsum("bi,ij,bj->b", local, unit, local)
    gradient = -(1.-floor)*penalty*rho.ravel()**(penalty-1)*energy
    return float(rhs @ u), gradient.reshape(ny, nx), residual, iterations, levels


def check(directory, case_path, check_derivative=False, state_solver=state):
    case = json.loads(case_path.read_text())
    opt, mesh = case["optimization"], case["mesh"]
    if (case["physics"] not in ("elasticity", "heat") or opt["design_filter"] != "two_field_density" or
            opt["material_interpolation"] != "SIMP" or opt.get("regularization_type", "none") != "none" or
            opt.get("penalty_continuation_iterations", 0) or case.get("constraints") or
            case.get("load", {}).get("cases")):
        raise ValueError("requires fixed two-field SIMP cantilever")
    nx, ny = mesh["nx"], mesh["ny"]
    prefix = directory / case["name"]
    def rows(suffix):
        with prefix.with_suffix(suffix).open() as stream:
            return list(csv.DictReader(stream))
    summary = json.loads(prefix.with_suffix(".optimization.json").read_text())
    x = np.array([float(r["design_value"]) for r in rows(".design.csv")]).reshape(ny, nx)
    lower = opt.get("minimum_density", .001)
    if np.any(~np.isfinite(x)) or np.any(x < lower-1e-12) or np.any(x > 1.+1e-12):
        raise ValueError("invalid design")
    dx, dy, radius = mesh["width"]/nx, mesh["height"]/ny, opt["filter_radius"]
    rx, ry = int(np.ceil(radius/dx)), int(np.ceil(radius/dy))
    j, i = np.ogrid[-ry:ry+1, -rx:rx+1]
    kernel = np.maximum(0., radius-np.sqrt((i*dx)**2+(j*dy)**2))
    norm = convolve(np.ones_like(x), kernel, mode="constant")
    rho = np.clip(convolve(x, kernel, mode="constant")/norm, lower, 1.)
    objective, physical, residual, iterations, levels = state_solver(case, rho)
    gradient = convolve(physical/norm, kernel, mode="constant").ravel()
    derivative_gap = None
    if check_derivative:
        direction = np.cos(.37*np.arange(x.size)).reshape(x.shape)
        direction[(x < lower+2e-4) | (x > 1.-2e-4)] = 0.
        h = 1e-4
        physical_direction = convolve(direction, kernel, mode="constant")/norm
        plus = state_solver(case, rho+h*physical_direction)[0]
        minus = state_solver(case, rho-h*physical_direction)[0]
        fd, adjoint = (plus-minus)/(2*h), float(gradient @ direction.ravel())
        derivative_gap = abs(fd-adjoint)/max(1e-10, abs(fd), abs(adjoint))
        if derivative_gap > 3e-4:
            raise ValueError(f"directional gradient mismatch: {derivative_gap}")
    gradient /= max(np.max(abs(gradient)), 1e-30)
    vg = convolve(np.ones_like(x)/norm, kernel, mode="constant").ravel()/x.size
    flat, volume = x.ravel(), float(rho.mean())
    target = opt["volume_fraction"]
    # Bound the multiplier search by the largest clipping breakpoint.
    low, high = flat-1., flat-lower
    events = np.unique(np.r_[0., (low-gradient)/vg, (high-gradient)/vg])
    events = events[np.isfinite(events) & (events >= 0.)]
    # Fit the multiplier using a bounded scalar search, then check its local
    # neighborhood. The projected infinity norm is the reported gate.
    from scipy.optimize import minimize_scalar
    def merit(lam):
        p = np.clip(gradient+lam*vg, low, high)
        return float(p @ p + (lam*(volume-target))**2)
    upper = max(1., float(events[-1]))
    fit = minimize_scalar(merit, bounds=(0., upper), method="bounded",
                          options=dict(xatol=1e-9))
    multiplier = float(fit.x) if fit.fun < merit(0.) else 0.
    stationarity = float(np.max(abs(np.clip(gradient+multiplier*vg, low, high))))
    gap = abs(objective-summary["final_objective"])/max(1., abs(objective))
    history, solves = rows(".csv"), rows(".linear-solves.csv")
    vals = np.array([float(r["compliance" if case["physics"] == "elasticity" else "objective"])
                     for r in history])
    if (gap > 2e-7 or abs(volume-target) > 1e-8 or
            len(history) != summary["iterations"]+1 or
            np.any(np.diff(vals) > 1e-8*np.maximum(1., vals[:-1])) or
            max(float(r["relative_true_residual"]) for r in solves) > 1e-8):
        raise ValueError("objective, volume, history or solve audit failed")
    if summary["stop_reason"] == "change_tolerance" and stationarity > opt["change_tolerance"]+1e-6:
        raise ValueError(f"stationarity gate failed: {stationarity}")
    return dict(grid=[nx, ny], objective=objective, relative_gap=gap, volume=volume,
                free_residual=residual, independent_cg_iterations=iterations, mg_levels=levels,
                multiplier=multiplier, projected_stationarity=stationarity,
                directional_relative_gap=derivative_gap,
                updates=summary["iterations"], stop_reason=summary["stop_reason"],
                last_change=float(history[-1]["max_design_change"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--case", type=Path, required=True)
    parser.add_argument("--check-derivative", action="store_true")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(check(args.directory, args.case, args.check_derivative), indent=2, allow_nan=False)+"\n")

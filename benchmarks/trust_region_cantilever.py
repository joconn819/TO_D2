#!/usr/bin/env python3
"""Bounded smooth NAND reference for SLSQP and trust-constr."""
import argparse
import json
from pathlib import Path
import time

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, minimize, minimize_scalar
from scipy.sparse.linalg import splu

from multiload_cantilever_reference import _element_stiffness, solve_load_case
from worst_case_elasticity_2d import filter_matrix

ROOT = Path(__file__).resolve().parents[1]


def run(nx, method, max_iterations, include_artifacts=False, physics="elasticity", native=None):
    if nx not in (8, 16) or physics not in ("elasticity", "heat"):
        raise ValueError("unsupported bounded pilot")
    heat = None
    case = json.loads((ROOT / "cases/elasticity-domain-regions-2d.json").read_text())
    case["mesh"].update(nx=nx, ny=nx//2)
    case["domain_regions"] = []
    case["optimization"]["filter_radius"] = .35
    if physics == "heat":
        from trust_region_heat import HeatProblem
        heat = HeatProblem(nx)
        case = json.loads((ROOT / "cases/heat-boundary-flux-2d.json").read_text())
        case["mesh"].update(nx=nx, ny=nx//2, width=2.)
    w, cell_area = filter_matrix(case)
    n = nx * (nx//2)
    x0 = np.full(n, .4)
    volume_gradient = np.asarray(w.T @ np.full(n, cell_area))
    volume_gradient /= volume_gradient.sum()
    def solve(x, gradient):
        if heat:
            return heat.solve((w @ x).reshape(nx//2, nx))
        return solve_load_case(case, case["load"], (w @ x).reshape(nx//2, nx),
                               return_gradient=gradient)
    initial = solve(x0, False)["compliance"]
    calls = 0
    cached_x, cached_state, cached_pair = None, None, None

    def reference_state(x, system):
        rho = np.clip(w @ x, 0., 1.).reshape(nx//2, nx)
        if heat:
            return heat.solve(rho, system)
        return solve_load_case(case, case["load"], rho, return_gradient=True,
                               return_system=system)

    def objective(x):
        nonlocal calls, cached_x, cached_state, cached_pair
        if cached_x is not None and np.array_equal(x, cached_x):
            return cached_pair
        calls += 1
        if native is None:
            cached_state = reference_state(x, method == "trust-constr")
            value = cached_state["compliance"]
            gradient = np.asarray(w.T @ cached_state["gradient"].ravel())
        else:
            value, gradient = native(x)
        cached_pair = value/initial, gradient/initial
        cached_x = x.copy()
        return cached_pair
    hx, hy = case["mesh"]["width"]/nx, case["mesh"]["height"]/(nx//2)
    unit = heat.unit if heat else _element_stiffness(hx, hy, case["material"]["young_modulus"],
                              case["material"]["poisson_ratio"])
    def hessian(x):
        objective(x)
        state = cached_state if native is None else reference_state(x, True)
        rho = w @ x
        u, free = state["temperature" if heat else "displacement"], state["free_dofs"]
        coupling = np.zeros((u.size, n))
        diagonal = np.zeros(n)
        for j in range(nx//2):
            for i in range(nx):
                cell = j*nx+i
                node = j*(nx+1)+i
                nodes = (node, node+1, node+nx+1, node+nx+2)
                dofs = list(nodes) if heat else [d for node in nodes for d in (2*node, 2*node+1)]
                local = u[dofs]
                coupling[dofs, cell] = 3*.999*rho[cell]**2 * (unit @ local)
                diagonal[cell] = 6*.999*rho[cell] * (local @ unit @ local)
        reduced = coupling[free]
        solved = splu(state["stiffness"][free][:, free].tocsc()).solve(reduced)
        physical_hessian = 2*reduced.T @ solved - np.diag(diagonal)
        dense_w = w.toarray()
        return dense_w.T @ physical_hessian @ dense_w / initial
    options = ({"maxiter": max_iterations, "ftol": 1e-11} if method == "SLSQP" else
               {"maxiter": max_iterations, "gtol": 1e-11 if native is not None else 1e-9, "xtol": 1e-10,
                "barrier_tol": 1e-9, "initial_barrier_parameter": .1 if native is not None else .01})
    hessian_error = None
    if method == "trust-constr":
        direction = np.random.default_rng(12).normal(size=n)
        direction /= np.linalg.norm(direction)
        product = hessian(x0) @ direction
        step = 1e-5
        finite = (objective(x0 + step*direction)[1] -
                  objective(x0 - step*direction)[1]) / (2*step)
        hessian_error = float(np.linalg.norm(product-finite) / np.linalg.norm(finite))
        if hessian_error > 1e-5:
            raise ValueError(f"reduced Hessian directional error {hessian_error}")
    history = []
    def record(x, *_):
        if include_artifacts:
            value, _gradient = objective(x)
            history.append(dict(compliance=float(value*initial),
                                volume_fraction=float(volume_gradient @ x)))
        return False
    record(x0)
    start = time.monotonic()
    result = minimize(objective, x0, method=method, jac=True,
                      hess=hessian if method == "trust-constr" else None,
                      bounds=Bounds(.001, 1., keep_feasible=method == "trust-constr"),
                      constraints=[LinearConstraint(volume_gradient, -np.inf, .4)],
                      options=options, callback=record if include_artifacts else None)
    elapsed = time.monotonic() - start
    value, gradient = objective(result.x)
    def stationarity(multiplier):
        projected = result.x - np.clip(result.x - gradient - multiplier*volume_gradient, .001, 1.)
        return float(np.max(np.abs(projected)))
    interior = (result.x > .001 + 1e-5) & (result.x < 1. - 1e-5)
    if not np.any(interior):
        raise ValueError("no interior variables for the volume multiplier estimate")
    multiplier_guess = max(0., float(np.median(-gradient[interior] / volume_gradient[interior])))
    estimate = minimize_scalar(stationarity, bounds=(0., max(1., 2*multiplier_guess)), method="bounded",
                               options={"xatol": 1e-9})
    volume = float(volume_gradient @ result.x)
    row = dict(mesh=[nx,nx//2], method=method, success=bool(result.success),
               message=str(result.message), iterations=int(result.nit), evaluations=calls,
               initial_compliance=initial, final_compliance=value*initial,
               volume_fraction=volume, projected_stationarity=estimate.fun,
               volume_multiplier=float(estimate.x),
               complementarity=abs(float(estimate.x)*(volume-.4)), elapsed_seconds=elapsed)
    if method == "trust-constr":
        row.update(gtol=options["gtol"], initial_barrier_parameter=options["initial_barrier_parameter"],
                   solver_optimality=float(result.optimality),
                   solver_constraint_violation=float(result.constr_violation),
                   hessian_fd_relative_error=hessian_error)
    if native is not None:
        errors = []
        for x in (x0, np.linspace(.2, .8, n), result.x):
            ref = reference_state(x, False)
            expected = np.asarray(w.T @ ref["gradient"].ravel())
            actual, derivative = native(x)
            errors.append(max(abs(actual/ref["compliance"]-1),
                              np.linalg.norm(derivative-expected)/np.linalg.norm(expected)))
        if not np.isfinite(errors).all() or max(errors) > 1e-8:
            raise ValueError(f"native response or gradient mismatch {errors}")
        row.update(state_solver="topd2_serial", native_check_errors=errors,
                   hessian_source="reference" if method == "trust-constr" else None)
    if heat:
        from check_heat_case_boundary_flux import reference
        check = reference.solve(case, np.asarray(w @ result.x).reshape(nx//2, nx))
        error = abs(check["thermal_compliance"]-row["final_compliance"])/row["final_compliance"]
        if not max(error, check["relative_heat_imbalance"], check["relative_free_residual"]) < 1e-9:
            raise ValueError("independent thermal reassembly failed")
        row.update(physics="heat", reassembly_error=error,
                   heat_imbalance=check["relative_heat_imbalance"],
                   free_residual=check["relative_free_residual"])
    if include_artifacts:
        return row, result.x, np.asarray(w @ result.x).reshape(nx//2, nx), history
    return row


def qualifies(row):
    return (row["success"] and row["volume_fraction"] <= .40001 and
            row["projected_stationarity"] < 3e-5 and row["complementarity"] < 3e-5)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--nx", type=int, choices=(8, 16), required=True)
    parser.add_argument("--method", choices=("SLSQP", "trust-constr"), required=True)
    parser.add_argument("--iterations", type=int, default=300)
    args = parser.parse_args()
    if not 1 <= args.iterations <= 300:
        parser.error("iterations must be in [1, 300]")
    row = run(args.nx, args.method, args.iterations)
    print(json.dumps(row, indent=2))
    if not qualifies(row):
        raise SystemExit(1)


if __name__ == "__main__":
    main()

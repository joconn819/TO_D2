#!/usr/bin/env python3
"""Bounded conservative KS volume reference for the L-bracket pilot.

This alternative provides a feasibility comparison for the local AL pilot.
It uses two KS inequalities, fixed projection and a stiffness floor.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.special import logsumexp

from l_bracket_stress_reference import von_mises
from rutsch_volume_al_pilot import Pilot


class Reference:
    def __init__(self, n):
        self.p = Pilot(n, 1e-6)
        self.cached_x = None
        self.cached = None
        self.evaluations = 0
        self.best_feasible = None

    def evaluate(self, x):
        if self.cached_x is not None and np.array_equal(x, self.cached_x):
            return self.cached
        if self.evaluations >= 200:
            raise RuntimeError("200-state evaluation budget exhausted")
        self.evaluations += 1
        p, m = self.p, self.p.model
        z = p.filter @ x
        t = np.tanh(5*(z-.5))
        den = 2*np.tanh(2.5)
        rho = 1e-9+(1.-1e-9)*(np.tanh(2.5)+t)/den
        dr = (1.-1e-9)*5*(1-t*t)/den
        mod = p.young*(1e-6+(1.-1e-6)*rho**3)
        matrix = coo_matrix(((mod[:, None, None]*p.unit).ravel(), (m.rows, m.cols)),
                            shape=(m.size, m.size)).tocsc()
        factor = splu(matrix[m.free][:, m.free])
        u = np.zeros(m.size)
        u[m.free] = factor.solve(m.force[m.free])
        stress = np.einsum("ab,bi,ci->ca", p.constitutive, p.center, u[m.dofs])
        vm, dvm = von_mises(stress)
        d = .2+.8*rho
        relax = rho/d
        gs = (relax*vm/70.-1.)[p.stress_cells]
        gd = -u[p.nodes]/.003-1.
        k = 40.
        ls, ld = logsumexp(k*gs), logsumexp(k*gd)
        ws = np.zeros(p.ns)
        ws[p.stress_cells] = np.exp(k*gs-ls)
        wd = np.exp(k*gd-ld)
        local = np.einsum("c,ca,ab,bi->ci", ws*relax/70., dvm, p.constitutive, p.center)
        rhs_s = np.zeros(m.size)
        np.add.at(rhs_s, m.dofs.ravel(), local.ravel())
        rhs_d = np.zeros(m.size)
        rhs_d[p.nodes] = -wd/.003
        rhs = np.column_stack((rhs_s, rhs_d))
        adj = np.zeros((m.size, 2))
        adj[m.free] = factor.solve(rhs[m.free], trans="T")
        contraction = np.stack([
            np.einsum("ci,ij,cj->c", adj[m.dofs, j], p.unit, u[m.dofs])
            for j in range(2)], axis=1)
        physical = -3*p.young*(1.-1e-6)*rho[:, None]**2*contraction
        physical[:, 0] += ws*.2/d**2*vm/70.
        gradients = np.column_stack((np.full(p.ns, 1./p.ns), physical))
        gradients = p.filter.T @ (dr[:, None]*gradients)
        values = np.array([rho.mean(), ls/k, ld/k])
        metrics = dict(volume=float(rho.mean()), stress_utilization=float(gs.max()+1),
                       displacement_utilization=float(gd.max()+1),
                       stress_ks_residual=float(ls/k), displacement_ks_residual=float(ld/k))
        if ls/k <= 0. and ld/k <= 0.:
            if self.best_feasible is None or values[0] < self.best_feasible[0]:
                self.best_feasible = (float(values[0]), x.copy())
        self.cached_x = x.copy()
        self.cached = values, gradients.T, metrics
        return self.cached

    def check_derivative(self):
        x = .7+.03*np.sin(np.arange(self.p.ns))
        direction = np.cos(np.arange(self.p.ns)*.37)
        _, grad, _ = self.evaluate(x)
        step = 1e-5
        fd = (self.evaluate(x+step*direction)[0]-self.evaluate(x-step*direction)[0])/(2*step)
        error = np.max(abs(fd-grad @ direction)/np.maximum(1., abs(fd)))
        if error > 2e-5:
            raise ValueError(f"gradient mismatch {error}")
        return float(error)

    def run(self, initial=None, objective_scale=1.):
        if not np.isfinite(objective_scale) or objective_scale <= 0.:
            raise ValueError("positive finite objective scale required")
        error = self.check_derivative()
        self.evaluations = 0
        def objective(x):
            v, g, _ = self.evaluate(x)
            return objective_scale*v[0], objective_scale*g[0]
        constraints = dict(type="ineq", fun=lambda x: -self.evaluate(x)[0][1:],
                           jac=lambda x: -self.evaluate(x)[1][1:])
        accepted = np.ones(self.p.ns) if initial is None else np.asarray(initial, dtype=float).copy()
        if initial is not None:
            if accepted.shape != (self.p.ns,) or np.any(~np.isfinite(accepted)) or np.any(accepted < 1e-9) or np.any(accepted > 1.):
                raise ValueError("invalid initial design")
            self.best_feasible = None
            if np.any(self.evaluate(accepted)[0][1:] > 1e-9):
                raise ValueError("initial design must be feasible")
        iterations = 0
        def callback(x):
            nonlocal accepted, iterations
            accepted = x.copy()
            iterations += 1
        try:
            result = minimize(objective, accepted, jac=True, method="SLSQP",
                              bounds=[(1e-9, 1.)]*self.p.ns, constraints=[constraints],
                              callback=callback, options=dict(maxiter=60, ftol=1e-9))
            accepted = result.x
            success, reason = bool(result.success), str(result.message)
        except RuntimeError as exc:
            if "evaluation budget exhausted" not in str(exc):
                raise
            success, reason = False, str(exc)
        # Return the lowest-volume feasible evaluated point if SLSQP stops early.
        if not success and self.best_feasible is not None:
            accepted = self.best_feasible[1]
        # Reassembly is a separate audit and does not advance the optimizer.
        used = self.evaluations
        self.evaluations = 0
        self.cached_x = None
        _, _, metrics = self.evaluate(accepted)
        return dict(grid=int(round((self.p.ns/.64)**.5)), method="slsqp_conservative_ks",
                    stiffness_floor=1e-6, beta=5., ks_parameter=40.,
                    iteration_cap=60, evaluation_cap=200, evaluations=used,
                    iterations=iterations, success=success,
                    stop_reason=reason, directional_relative_error=error,
                    **metrics, history=[dict(beta=5., **metrics)], design=accepted.tolist())


    def run_move_limited(self):
        error = self.check_derivative()
        self.evaluations = 0
        x = np.ones(self.p.ns)
        constraints = dict(type="ineq", fun=lambda v: -self.evaluate(v)[0][1:],
                           jac=lambda v: -self.evaluate(v)[1][1:])
        history = []
        reason = "subproblem budget reached"
        for stage in range(20):
            bounds = list(zip(np.maximum(1e-9, x-.05), np.minimum(1., x+.05), strict=True))
            try:
                result = minimize(lambda v: self.evaluate(v)[:2][0][0], x,
                    jac=lambda v: self.evaluate(v)[1][0], method="SLSQP",
                    bounds=bounds, constraints=[constraints],
                    options=dict(maxiter=5, ftol=1e-9))
                x = result.x
                _, _, metrics = self.evaluate(x)
                history.append(dict(stage=stage+1, **metrics))
            except RuntimeError as exc:
                if "evaluation budget exhausted" not in str(exc):
                    raise
                reason = str(exc)
                break
        used = self.evaluations
        if self.best_feasible is not None:
            x = self.best_feasible[1]
        self.evaluations = 0
        self.cached_x = None
        _, _, metrics = self.evaluate(x)
        return dict(grid=int(round((self.p.ns/.64)**.5)), method="move_limited_slsqp_ks",
                    stiffness_floor=1e-6, beta=5., ks_parameter=40., move_limit=.05,
                    stage_cap=20, iterations_per_stage=5, evaluation_cap=200,
                    evaluations=used, stop_reason=reason, success=False,
                    directional_relative_error=error, **metrics,
                    history=[dict(beta=5., **metrics)], stages=history, design=x.tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", type=int, choices=(20, 40), default=20)
    parser.add_argument("--move-limited", action="store_true")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    reference = Reference(args.grid)
    result = reference.run_move_limited() if args.move_limited else reference.run()
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")

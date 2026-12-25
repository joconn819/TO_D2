#!/usr/bin/env python3
"""Bounded feasible descent for the source-grid bracket with local constraints."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.special import logsumexp

from l_bracket_stress_reference import von_mises
from rutsch_volume_al_pilot import Pilot


class Reference:
    def __init__(self):
        self.p = Pilot(200, 0., "zero_exterior")
        self.evaluations = 0

    def evaluate(self, x):
        self.evaluations += 1
        if self.evaluations > 100:
            raise RuntimeError("evaluation budget exhausted")
        p, m = self.p, self.p.model
        z = p.filter @ x
        t = np.tanh(5*(z-.5))
        rho = 1e-9+(1.-1e-9)*(np.tanh(2.5)+t)/(2*np.tanh(2.5))
        dr = (1.-1e-9)*5*(1-t*t)/(2*np.tanh(2.5))
        matrix = coo_matrix((((p.young*rho**3)[:, None, None]*p.unit).ravel(),
                             (m.rows, m.cols)), shape=(m.size,)*2).tocsc()
        factor = splu(matrix[m.free][:, m.free])
        u = np.zeros(m.size)
        u[m.free] = factor.solve(m.force[m.free])
        stress = np.einsum("ab,bi,ci->ca", p.constitutive, p.center, u[m.dofs])
        vm, dvm = von_mises(stress)
        den = .2+.8*rho
        relax = rho/den
        gs = (relax*vm/70.-1.)[p.stress_cells]
        gd = -u[p.nodes]/.003-1.
        k = 2000.
        ls, ld = logsumexp(k*gs), logsumexp(k*gd)
        ws = np.zeros(p.ns)
        ws[p.stress_cells] = np.exp(k*gs-ls)
        wd = np.exp(k*gd-ld)
        local = np.einsum("c,ca,ab,bi->ci", ws*relax/70., dvm, p.constitutive, p.center)
        rhs = np.zeros((m.size, 2))
        np.add.at(rhs[:, 0], m.dofs.ravel(), local.ravel())
        rhs[p.nodes, 1] = -wd/.003
        adj = np.zeros_like(rhs)
        adj[m.free] = factor.solve(rhs[m.free], trans="T")
        physical = np.empty((p.ns, 3))
        physical[:, 0] = 1./p.ns
        for j in range(2):
            contraction = np.einsum("ci,ij,cj->c", adj[m.dofs, j], p.unit, u[m.dofs])
            physical[:, j+1] = -3*p.young*rho**2*contraction
        physical[:, 1] += ws*.2/den**2*vm/70.
        gradients = np.asarray(p.filter.T @ (dr[:, None]*physical)).T
        values = np.array([rho.mean(), ls/k, ld/k])
        metrics = dict(volume=float(values[0]), stress_utilization=float(gs.max()+1),
                       displacement_utilization=float(gd.max()+1),
                       stress_ks_residual=float(values[1]), displacement_ks_residual=float(values[2]))
        return values, gradients, metrics


def feasible_direction(g, jac, target, lo, hi, initial):
    """Polish the two dual coordinates to satisfy the linearized bounds."""
    lam = initial.copy()
    for _ in range(40):
        for i in range(2):
            def residual(value):
                trial = lam.copy()
                trial[i] = value
                return float(jac[i] @ np.clip(-g-trial @ jac, lo, hi)-target[i])
            if residual(0.) <= 0.:
                lam[i] = 0.
                continue
            upper = max(1., lam[i])
            while residual(upper) > 0. and upper < 1e12:
                upper *= 2.
            if residual(upper) > 0.:
                return lam, np.clip(-g-lam @ jac, lo, hi)
            lam[i] = brentq(residual, 0., upper, xtol=1e-12)
        d = np.clip(-g-lam @ jac, lo, hi)
        r = jac @ d-target
        if np.max(r) <= 1e-10 and np.max(abs(lam*r)) <= 1e-9:
            break
    return lam, np.clip(-g-lam @ jac, lo, hi)


def run(seed, correction=False):
    data = json.loads(seed.read_text())
    if data["grid"] != [200, 200] or data["stiffness_floor"] != 0. or data["padding"] != "zero_exterior":
        raise ValueError("requires the exact-stiffness source-grid pilot")
    ref = Reference()
    x = np.asarray(data["design"], dtype=float)
    if x.shape != (ref.p.ns,) or np.any(~np.isfinite(x)) or np.any(x < 1e-9) or np.any(x > 1.):
        raise ValueError("invalid seed")
    probe = .65+.03*np.sin(.3*np.arange(x.size))
    direction = np.cos(.4*np.arange(x.size))
    _, analytic, _ = ref.evaluate(probe)
    h = 1e-4
    fd = (ref.evaluate(probe+h*direction)[0]-ref.evaluate(probe-h*direction)[0])/(2*h)
    derivative_error = float(np.max(abs(fd-analytic @ direction)/np.maximum(1., abs(fd))))
    if derivative_error > 2e-5:
        raise ValueError(f"KS derivative mismatch {derivative_error}")
    # Restore to the stricter KS bounds before taking feasible steps.
    values, gradients, metrics = ref.evaluate(x)
    alpha = 0.
    for alpha in (1e-4, .001, .01, .05, .2, 1.) if np.any(values[1:] > -1e-6) else (0.,):
        trial = x+alpha*(1.-x)
        v, g, m = ref.evaluate(trial)
        if np.all(v[1:] <= -1e-6):
            x, values, gradients, metrics = trial, v, g, m
            break
    else:
        raise ValueError("could not restore KS feasibility")
    history = [dict(update=0, beta=5., **metrics)]
    attempts = []
    multipliers = np.zeros(2)
    reason = "iteration limit"
    for iteration in range(60):
        g = gradients[0]/max(np.max(abs(gradients[0])), 1e-30)
        scales = np.maximum(np.max(abs(gradients[1:]), axis=1), 1e-30)
        jac = gradients[1:]/scales[:, None]
        accepted = False
        for move in (.02, .005, .001):
            lo, hi = np.maximum(1e-9-x, -move), np.minimum(1.-x, move)
            target = (-max(1e-7, .1*move**2)-values[1:])/scales
            def dual(lam):
                d = np.clip(-g-lam @ jac, lo, hi)
                q = g @ d+.5*(d @ d)+lam @ (jac @ d-target)
                return -float(q), -(jac @ d-target)
            fit = minimize(dual, multipliers, jac=True, method="L-BFGS-B",
                           bounds=[(0., None)]*2, options=dict(maxiter=100, ftol=1e-15))
            multipliers, direction = feasible_direction(g, jac, target, lo, hi, fit.x)
            slope = float(gradients[0] @ direction)
            linear_violation = float(np.max(jac @ direction-target))
            attempts.append(dict(iteration=iteration+1, move=move, slope=slope,
                                 linear_violation=linear_violation, dual_success=bool(fit.success)))
            if slope >= -1e-12 or linear_violation > 1e-7:
                continue
            for power in range(10):
                if ref.evaluations >= 100:
                    reason = "evaluation limit"
                    break
                step = .5**power
                trial = x+step*direction
                v, dg, m = ref.evaluate(trial)
                if correction:
                    for _ in range(2):
                        if np.all(v[1:] <= 0.) or ref.evaluations >= 100:
                            break
                        scale = np.maximum(np.max(abs(dg[1:]), axis=1), 1e-30)
                        jacobian = dg[1:]/scale[:, None]
                        rhs = (-1e-8-v[1:])/scale
                        _, delta = feasible_direction(np.zeros_like(x), jacobian, rhs,
                            1e-9-trial, 1.-trial, np.zeros(2))
                        trial = np.clip(trial+delta, 1e-9, 1.)
                        v, dg, m = ref.evaluate(trial)
                actual_slope = float(gradients[0] @ (trial-x))
                if np.all(v[1:] <= 0.) and actual_slope < 0. and v[0] <= values[0]+1e-4*actual_slope:
                    x, values, gradients, metrics = trial, v, dg, m
                    history.append(dict(update=iteration+1, beta=5., step=step, **metrics))
                    accepted = True
                    break
            if accepted or reason == "evaluation limit":
                break
        if not accepted:
            if reason != "evaluation limit":
                reason = "no feasible descent step"
            break
    return dict(grid=[200, 200], stiffness_floor=0., padding="zero_exterior",
                method="source_ks_feasible_direction", beta=5., ks_parameter=2000.,
                second_order_correction=correction,
                iteration_cap=60, evaluation_cap=100, evaluations=ref.evaluations,
                iterations=len(history)-1, stop_reason=reason, restoration_fraction=alpha,
                directional_relative_error=derivative_error,
                seed=str(seed), history=history, attempts=attempts, design=x.tolist(), **metrics)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=Path)
    parser.add_argument("--correction", action="store_true")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.seed, args.correction), indent=2, allow_nan=False)+"\n")

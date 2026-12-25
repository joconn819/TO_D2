"""Bounded conservative-KS augmented Lagrangian screen for the source bracket.

The original local constraints are checked on every evaluation. This is an
alternative optimization screen, with fixed projection and assumed padding.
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
from rutsch_source_projection_sdm import SourceProjectionPilot, design_minimum


def evaluate(pilot, x, beta=5., kappa=2000.):
    m = pilot.model
    rho, dr = pilot.project(pilot.filter @ x + pilot.filter_offset, beta)
    modulus = pilot.young*rho**3
    matrix = coo_matrix(((modulus[:, None, None]*pilot.unit).ravel(),
                         (m.rows, m.cols)), shape=(m.size, m.size)).tocsc()
    factor = splu(matrix[m.free][:, m.free])
    u = np.zeros(m.size)
    u[m.free] = factor.solve(m.force[m.free])
    base = np.einsum("ab,bi,ci->ca", pilot.constitutive, pilot.center, u[m.dofs])
    vm, dvm = von_mises(base)
    den = .2+.8*rho
    relax = rho/den
    gs = (relax*vm/pilot.stress_limit-1.)[pilot.stress_cells]
    gd = -u[pilot.nodes]/pilot.displacement_limit-1.
    ls, ld = logsumexp(kappa*gs), logsumexp(kappa*gd)
    ws = np.zeros(pilot.ns)
    ws[pilot.stress_cells] = np.exp(kappa*gs-ls)
    wd = np.exp(kappa*gd-ld)
    local = np.einsum("c,ca,ab,bi->ci", ws*relax/pilot.stress_limit,
                      dvm, pilot.constitutive, pilot.center)
    # Return separate gradients, allowing independent inequality multipliers.
    rhs_s = np.zeros(m.size)
    rhs_d = np.zeros(m.size)
    np.add.at(rhs_s, m.dofs.ravel(), local.ravel())
    rhs_d[pilot.nodes] -= wd/pilot.displacement_limit
    adj = np.zeros((m.size, 2))
    adj[m.free] = factor.solve(np.column_stack((rhs_s, rhs_d))[m.free], trans="T")
    gradients = []
    for j in range(2):
        contraction = np.einsum("ci,ij,cj->c", adj[m.dofs, j], pilot.unit, u[m.dofs])
        explicit = ws*.2/den**2*vm/pilot.stress_limit if j == 0 else 0.
        physical = explicit-3*pilot.young*rho**2*contraction
        gradients.append(pilot.filter.T @ (dr*physical))
    objective_gradient = pilot.filter.T @ (dr/pilot.ns)
    metrics = dict(volume=float(rho.mean()), stress_utilization=float(gs.max()+1),
                   displacement_utilization=float(gd.max()+1),
                   maximum_violation=float(max(0., gs.max(), gd.max())))
    return float(rho.mean()), np.asarray(objective_gradient), np.array([ls, ld])/kappa, np.array(gradients), metrics


def check_gradient():
    pilot = SourceProjectionPilot(20)
    x = .6+.03*np.sin(np.arange(pilot.ns)*.3)
    direction = np.cos(np.arange(pilot.ns)*.7)
    center = evaluate(pilot, x)
    h = 2e-6
    plus, minus = evaluate(pilot, x+h*direction), evaluate(pilot, x-h*direction)
    fd = np.r_[(plus[0]-minus[0])/(2*h), (plus[2]-minus[2])/(2*h)]
    analytic = np.r_[center[1] @ direction, center[3] @ direction]
    error = np.max(abs(fd-analytic)/np.maximum(1e-7, np.maximum(abs(fd), abs(analytic))))
    if error > 2e-5:
        raise ValueError(f"KS directional error {error}")
    return float(error)


def run(seed):
    data = json.loads(seed.read_text())
    if data["grid"] != [200, 200] or data["stiffness_floor"] != 0.:
        raise ValueError("requires an exact-stiffness source-grid seed")
    pilot = SourceProjectionPilot(200)
    x = np.asarray(data["design"], dtype=float)
    lower = design_minimum(5.)
    if x.shape != (pilot.ns,) or np.any(~np.isfinite(x)) or np.any(x < lower) or np.any(x > 1.):
        raise ValueError("invalid seed")
    evaluations = 0
    best, best_metrics = None, None
    last = x.copy()
    stages = []

    def call(y):
        nonlocal evaluations, best, best_metrics, last
        if evaluations >= 100:
            raise RuntimeError("evaluation limit")
        evaluations += 1
        last = y.copy()
        result = evaluate(pilot, y)
        metrics = result[4]
        if metrics["maximum_violation"] == 0. and (
                best is None or metrics["volume"] < best_metrics["volume"]):
            best, best_metrics = y.copy(), metrics.copy()
        return result

    call(x)
    multipliers = np.zeros(2)
    reason = "evaluation_limit"
    for penalty in (10., 100., 1000., 10000.):
        cached_x = cached = None
        def objective(y):
            nonlocal cached_x, cached
            if cached_x is not None and np.array_equal(y, cached_x):
                return cached
            if evaluations >= 80:
                raise RuntimeError("optimization budget")
            volume, dv, g, jac, _ = call(y)
            h = np.maximum(0., multipliers+penalty*g)
            cached_x = y.copy()
            cached = (volume+np.sum(h*h-multipliers*multipliers)/(2*penalty),
                      dv+h @ jac)
            return cached
        try:
            fit = minimize(objective, x, jac=True, method="L-BFGS-B",
                           bounds=[(lower, 1.)]*pilot.ns,
                           options=dict(maxiter=20, maxfun=40, ftol=1e-13))
            x = fit.x
            _, _, g, _, _ = call(x)
            multipliers = np.maximum(0., multipliers+penalty*g)
            stages.append(dict(penalty=penalty, evaluation=evaluations,
                               ks_residuals=g.tolist()))
        except RuntimeError as error:
            if str(error) != "optimization budget":
                raise
            break
    # Reserve the final evaluations for a checked feasible segment restoration.
    trial = last.copy()
    anchor = np.ones_like(trial)
    if call(anchor)[4]["maximum_violation"] != 0.:
        raise ValueError("solid anchor infeasible")
    lo, hi = 0., 1.
    while evaluations < 100:
        alpha = .5*(lo+hi)
        if call(trial+alpha*(anchor-trial))[4]["maximum_violation"] == 0.:
            hi = alpha
        else:
            lo = alpha
    return dict(grid=[200, 200], stiffness_floor=0., padding="active",
                method="conservative_ks_al", projection="source_inverse",
                ks_parameter=2000., beta=5.,
                evaluation_cap=100, evaluations=evaluations, stop_reason=reason,
                seed=str(seed), stages=stages, history=[dict(beta=5., **best_metrics)],
                design=best.tolist(), **best_metrics)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=Path, nargs="?")
    parser.add_argument("--check-gradient", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.check_gradient:
        print(json.dumps({"directional_relative_error": check_gradient()}, indent=2))
    else:
        if not args.seed or not args.output:
            parser.error("seed and --output are required")
        args.output.write_text(json.dumps(run(args.seed), allow_nan=False)+"\n")

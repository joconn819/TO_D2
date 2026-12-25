#!/usr/bin/env python3
"""Independent bounded L-bracket optimization with two distinct load states."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree
from scipy.special import logsumexp

from l_bracket_stress_reference import LBracket, element_operators, von_mises


class ScopedBracket:
    def __init__(self, n, nz=0, stress_limit=70., displacement_limit=.003):
        self.model = m = LBracket(n, nz)
        self.stress_limit, self.displacement_limit = stress_limit, displacement_limit
        if min(stress_limit, displacement_limit) <= 0:
            raise ValueError("positive limits required")
        self.young = 1e5
        spacing = (1/n, 1/n, .2/nz) if nz else (1/n, 1/n)
        _, _, b, self.d, self.ke = element_operators(spacing, .3)
        self.center = b.mean(axis=0)
        self.n = len(m.dofs)
        centers = (m.origins+.5)*np.asarray(spacing)
        polygon = np.array([(0., 0.), (1., 0.), (1., .4), (.4, .4), (.4, 1.), (0., 1.)])
        xy = centers[:, :2]
        distances = []
        for a, b in zip(polygon, np.roll(polygon, -1, axis=0), strict=True):
            edge = b-a
            t = np.clip((xy-a) @ edge/(edge @ edge), 0., 1.)
            distances.append(np.linalg.norm(xy-a-t[:, None]*edge, axis=1))
        self.stress_cells = np.min(distances, axis=0) >= .015
        radius = 1.5/n
        tree = cKDTree(centers)
        dist = tree.sparse_distance_matrix(tree, radius, output_type="coo_matrix")
        weights = csr_matrix((np.maximum(0., radius-dist.data), (dist.row, dist.col)),
                             shape=(self.n, self.n))
        self.filter = weights.multiply(1./np.asarray(weights.sum(axis=1))).tocsr()
        self.force_s = m.force.copy()
        self.force_d = np.zeros(m.size)
        self.force_d[0::m.dim] = -m.force[1::m.dim]
        self.displacement_dofs = np.setdiff1d(np.arange(0, m.size, m.dim), m.fixed)

    def evaluate(self, x):
        m = self.model
        rho = self.filter @ x
        modulus = self.young*rho**3
        matrix = coo_matrix(((modulus[:, None, None]*self.ke).ravel(), (m.rows, m.cols)),
                            shape=(m.size, m.size)).tocsc()
        factor = splu(matrix[m.free][:, m.free])
        us, ud = np.zeros(m.size), np.zeros(m.size)
        us[m.free] = factor.solve(self.force_s[m.free])
        ud[m.free] = factor.solve(self.force_d[m.free])
        base = np.einsum("ab,bi,ci->ca", self.young*self.d, self.center, us[m.dofs])
        vm, dvm = von_mises(base)
        den = .2+.8*rho
        relax = rho/den
        gs = (relax*vm/self.stress_limit-1)[self.stress_cells]
        gd = ud[self.displacement_dofs]/self.displacement_limit-1
        # Unnormalized log-sum-exp bounds the maximum of each separate family.
        kappa = 40.
        ls, ld = logsumexp(kappa*gs), logsumexp(kappa*gd)
        ws, wd = np.zeros(self.n), np.exp(kappa*gd-ld)
        ws[self.stress_cells] = np.exp(kappa*gs-ls)
        rhs_s, rhs_d = np.zeros(m.size), np.zeros(m.size)
        local = np.einsum("c,ca,ab,bi->ci", ws*relax/self.stress_limit, dvm,
                          self.young*self.d, self.center)
        np.add.at(rhs_s, m.dofs.ravel(), local.ravel())
        rhs_d[self.displacement_dofs] = wd/self.displacement_limit
        gradients = []
        for u, rhs, explicit in (
            (us, rhs_s, ws*.2/den**2*vm/self.stress_limit),
            (ud, rhs_d, np.zeros(self.n)),
        ):
            adj = np.zeros(m.size)
            adj[m.free] = factor.solve(rhs[m.free], trans="T")
            contraction = np.einsum("ci,ij,cj->c", adj[m.dofs], self.ke, u[m.dofs])
            gradients.append(self.filter.T @ (explicit-3*self.young*rho**2*contraction))
        volume_gradient = self.filter.T @ np.full(self.n, 1./self.n)
        metrics = dict(volume=float(rho.mean()), stress_utilization=float(gs.max()+1),
                       displacement_utilization=float(gd.max()+1),
                       stress_ks_residual=float(ls/kappa), displacement_ks_residual=float(ld/kappa),
                       state_residual=max(float(np.linalg.norm((matrix@u-f)[m.free]) /
                           np.linalg.norm(f[m.free])) for u, f in
                           ((us, self.force_s), (ud, self.force_d))))
        return rho.mean(), np.asarray(volume_gradient), np.array([ls, ld])/kappa, np.array(gradients), metrics

    def check_derivatives(self):
        x = .65+.04*np.sin(np.arange(self.n)*.3)
        direction = np.cos(np.arange(self.n)*.7)
        _, grad, _, jac, _ = self.evaluate(x)
        step = 1e-5
        plus, minus = self.evaluate(x+step*direction), self.evaluate(x-step*direction)
        fd = np.r_[(plus[0]-minus[0])/(2*step), (plus[2]-minus[2])/(2*step)]
        adj = np.r_[grad @ direction, jac @ direction]
        error = float(np.max(abs(fd-adj)/np.maximum(1e-7, np.maximum(abs(fd), abs(adj)))))
        if error > 2e-5:
            raise ValueError(f"directional derivative mismatch {error}")
        return error

    def optimize(self, restore=False, scale_objective=False):
        # Cache each state evaluation so objective and constraints share solves.
        cache = {}
        count = 0
        best = {}
        optimization_limit = 83 if restore else 100
        limit = optimization_limit
        def evaluate(x):
            nonlocal count
            if "x" not in cache or not np.array_equal(x, cache["x"]):
                if count >= limit:
                    raise EvaluationLimit
                cache["result"] = self.evaluate(x)
                cache["x"] = x.copy()
                count += 1
                value, _, residuals, _, _ = cache["result"]
                violation = max(0., float(np.max(residuals))-1e-7)
                score = (violation > 0., violation if violation > 0. else value)
                if not best or score < best["score"]:
                    best.update(score=score, x=x.copy(), result=cache["result"])
            return cache["result"]
        initial = np.ones(self.n)
        objective_scale = float(self.n) if scale_objective else 1.
        try:
            result = minimize(lambda x: objective_scale*evaluate(x)[0], initial,
                              jac=lambda x: objective_scale*evaluate(x)[1], method="SLSQP",
                              bounds=[(.05, 1.)]*self.n,
                              constraints=[dict(type="ineq", fun=lambda x: -evaluate(x)[2],
                                                jac=lambda x: -evaluate(x)[3])],
                              options=dict(maxiter=70, ftol=1e-9))
            design, metrics = result.x, evaluate(result.x)[4]
            iterations, success, message = int(result.nit), bool(result.success), str(result.message)
        except EvaluationLimit:
            design, metrics = best["x"], best["result"][4]
            iterations, success, message = None, False, "Evaluation limit reached; retained best evaluated field"
        fraction = 0.
        if restore:
            limit = 100
            if max(metrics["stress_ks_residual"], metrics["displacement_ks_residual"]) > -1e-8:
                solid = np.ones(self.n)
                solid_result = evaluate(solid)
                if np.max(solid_result[2]) <= -1e-8:
                    base = design.copy()
                    low, high = 0., 1.
                    design, metrics = solid, solid_result[4]
                    for _ in range(16):
                        alpha = (low+high)/2
                        trial = base+alpha*(solid-base)
                        trial_result = evaluate(trial)
                        if np.max(trial_result[2]) <= -1e-8:
                            high, design, metrics = alpha, trial, trial_result[4]
                        else:
                            low = alpha
                    fraction = high
                    success = False
                    message += "; feasible restoration applied"
                else:
                    message += "; solid anchor infeasible"
        return dict(method="separate_state_slsqp_screen", stress_case="downward",
                    displacement_case="horizontal", stress_limit=self.stress_limit,
                    displacement_limit=self.displacement_limit, evaluations=count,
                    iterations=iterations, success=success,
                    stop_message=message, restoration_fraction=fraction,
                    objective_scale=objective_scale,
                    metrics=metrics, design=design.tolist())


class EvaluationLimit(Exception):
    """The bounded screen has exhausted its state evaluations."""


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", type=int, choices=(20, 40), default=20)
    parser.add_argument("--depth-cells", type=int, choices=(0, 2), default=0)
    parser.add_argument("--stress-limit", type=float, default=70.)
    parser.add_argument("--displacement-limit", type=float, default=.003)
    parser.add_argument("--restore", action="store_true", help="reserve evaluations for feasibility restoration")
    parser.add_argument("--scale-objective", action="store_true", help="scale volume by active cell count")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    bracket = ScopedBracket(args.grid, args.depth_cells, args.stress_limit, args.displacement_limit)
    error = bracket.check_derivatives()
    result = bracket.optimize(args.restore, args.scale_objective)
    result.update(grid=[args.grid, args.grid]+([args.depth_cells] if args.depth_cells else []),
                  directional_relative_error=error)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")

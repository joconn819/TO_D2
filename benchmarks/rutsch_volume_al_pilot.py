#!/usr/bin/env python3
"""Bounded source-inspired L-bracket volume pilot with local AL constraints.

Uses a normalized active-cell filter and L-BFGS-B. Padding and the source
steepest-descent update are still qualification gaps.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree

from l_bracket_stress_reference import LBracket, element_operators, von_mises


class Pilot:
    def __init__(self, n, stiffness_floor=0., padding="active", stress_limit=70., displacement_limit=.003):
        if padding not in ("active", "zero_exterior", "boundary_solid"):
            raise ValueError("unsupported padding")
        if not (np.isfinite(stress_limit) and stress_limit > 0. and
                np.isfinite(displacement_limit) and displacement_limit > 0.):
            raise ValueError("positive finite response limits required")
        self.stress_limit, self.displacement_limit = stress_limit, displacement_limit
        self.stiffness_floor = stiffness_floor
        self.padding = padding
        self.model = m = LBracket(n)
        self.young, self.epsilon = 1e5, .2
        _, _, b, d, self.unit = element_operators((1/n, 1/n), .3)
        self.center, self.constitutive = b.mean(axis=0), self.young*d
        centers = (m.origins+.5)/n
        neighbors = cKDTree(centers).query_ball_point(centers, .015)
        rows, cols, data = [], [], []
        for i, ids in enumerate(neighbors):
            weights = np.maximum(0., .015-np.linalg.norm(centers[ids]-centers[i], axis=1))
            rows.extend([i]*len(ids))
            cols.extend(ids)
            data.extend(weights/weights.sum())
        self.filter = csr_matrix((data, (rows, cols)), shape=(len(centers),)*2)
        self.filter_offset = 0.
        self.nodes = np.setdiff1d(np.arange(1, m.size, 2), m.fixed)
        self.ns, self.nd = len(centers), len(self.nodes)
        polygon = np.array([(0., 0.), (1., 0.), (1., .4), (.4, .4), (.4, 1.), (0., 1.)])
        distances = []
        for a, b in zip(polygon, np.roll(polygon, -1, axis=0), strict=True):
            edge = b-a
            t = np.clip((centers-a) @ edge/(edge @ edge), 0., 1.)
            distances.append(np.linalg.norm(centers-a-t[:, None]*edge, axis=1))
        self.stress_cells = np.min(distances, axis=0) >= .015
        self.nstress = int(self.stress_cells.sum())
        if padding in ("zero_exterior", "boundary_solid"):
            from rutsch_padding_screen import zero_exterior_filter
            self.filter = zero_exterior_filter(self, n)[0]
        if padding == "boundary_solid":
            from rutsch_boundary_filter import boundary_solid_offset
            self.filter_offset = boundary_solid_offset(self, n)

    def project(self, filtered, beta):
        denominator = 2*np.tanh(beta/2)
        t = np.tanh(beta*(filtered-.5))
        rho = 1e-9 + (1.-1e-9)*(np.tanh(beta/2)+t)/denominator
        projection_derivative = (1.-1e-9)*beta*(1-t*t)/denominator
        return rho, projection_derivative

    def evaluate(self, x, beta, multipliers, penalties, gradient=True, details=False):
        m = self.model
        filtered = self.filter @ x + self.filter_offset
        rho, projection_derivative = self.project(filtered, beta)
        modulus = self.young*(self.stiffness_floor+(1.-self.stiffness_floor)*rho**3)
        matrix = coo_matrix(((modulus[:, None, None]*self.unit).ravel(),
                             (m.rows, m.cols)), shape=(m.size, m.size)).tocsc()
        factor = splu(matrix[m.free][:, m.free])
        u = np.zeros(m.size)
        u[m.free] = factor.solve(m.force[m.free])
        base = np.einsum("ab,bi,ci->ca", self.constitutive, self.center, u[m.dofs])
        vm, dvm = von_mises(base)
        den = self.epsilon+(1-self.epsilon)*rho
        relax = rho/den
        gs = relax*vm/self.stress_limit-1.
        gd = -u[self.nodes]/self.displacement_limit-1.
        g = np.r_[gs[self.stress_cells], gd]
        h = np.maximum(0., multipliers+penalties*g)
        value = rho.mean()+np.sum((h*h-multipliers*multipliers)/(2*penalties))
        metrics = dict(volume=float(rho.mean()), stress_utilization=float(gs[self.stress_cells].max()+1),
                       displacement_utilization=float(gd.max()+1),
                       maximum_violation=float(max(0., g.max())))
        if not gradient:
            return float(value), g, metrics
        hs = np.zeros(self.ns)
        hs[self.stress_cells] = h[:self.nstress]
        hd = h[self.nstress:]
        local = np.einsum("c,ca,ab,bi->ci", hs*relax/self.stress_limit, dvm,
                          self.constitutive, self.center)
        rhs = np.zeros(m.size)
        np.add.at(rhs, m.dofs.ravel(), local.ravel())
        rhs[self.nodes] -= hd/self.displacement_limit
        adjoint = np.zeros(m.size)
        adjoint[m.free] = factor.solve(rhs[m.free], trans="T")
        contraction = np.einsum("ci,ij,cj->c", adjoint[m.dofs], self.unit, u[m.dofs])
        physical_gradient = (1./self.ns + hs*self.epsilon/den**2*vm/self.stress_limit
                             - 3*self.young*(1.-self.stiffness_floor)*rho**2*contraction)
        dx = self.filter.T @ (projection_derivative*physical_gradient)
        if details:
            return float(value), np.asarray(dx), g, metrics
        return float(value), np.asarray(dx)

    def run(self, updates, continuation_updates):
        x = np.ones(self.ns)
        multipliers = np.zeros(self.nstress+self.nd)
        history = []
        evaluations = 0
        for iteration in range(0, updates, 20):
            fraction = min(1., (iteration+20)/continuation_updates)
            beta = .1*(5./.1)**fraction
            r = .01*(1e4/.01)**fraction
            penalties = np.r_[np.full(self.nstress, r/self.nstress), np.full(self.nd, r/self.nd)]
            result = minimize(lambda v: self.evaluate(v, beta, multipliers, penalties),
                              x, jac=True, method="L-BFGS-B", bounds=[(1e-9, 1.)]*self.ns,
                              options=dict(maxiter=min(20, updates-iteration), ftol=1e-12,
                                           maxls=30))
            if not np.all(np.isfinite(result.x)) or not np.isfinite(result.fun):
                raise ValueError("nonfinite optimization result")
            x = result.x
            evaluations += result.nfev
            _, g, metrics = self.evaluate(x, beta, multipliers, penalties, False)
            multipliers = np.maximum(0., multipliers+penalties*g)
            history.append(dict(iteration=iteration+min(20, updates-iteration), beta=beta,
                                penalty=r, inner_iterations=int(result.nit), **metrics))
        return dict(grid=[int(round((self.ns/.64)**.5))]*2, active_cells=self.ns,
                    evaluation_count=evaluations, update_cap=updates, continuation_updates=continuation_updates, stiffness_floor=self.stiffness_floor,
                    stop_reason="pilot_budget",
                    history=history, design=x.tolist())

    def run_sdm(self, updates, seed=None, feasible_seed=None):
        """Normalized steepest descent with adaptive per-cell move limits."""
        x = np.ones(self.ns)
        if seed is not None:
            source = json.loads(seed.read_text())
            coarse = source["grid"][0]
            fine = int(round((self.ns/.64)**.5))
            if (coarse != 20 or fine != 40 or source["history"][-1]["beta"] != 5. or
                    source.get("stiffness_floor") != self.stiffness_floor or
                    source.get("padding", "active") != self.padding):
                raise ValueError("seed requires a matching 20-to-40 pilot at beta 5")
            origins = self.model.origins
            coarse_origins = LBracket(coarse).origins
            lookup = {tuple(p): v for p, v in zip(coarse_origins, source["design"], strict=True)}
            x = np.array([lookup[tuple(p//2)] for p in origins])
        if feasible_seed is not None:
            if seed is not None:
                raise ValueError("choose one seed")
            source = json.loads(feasible_seed.read_text())
            if (source["grid"] != int(round((self.ns/.64)**.5)) or
                    source["beta"] != 5. or source["stiffness_floor"] != self.stiffness_floor or
                    source.get("padding", "active") != self.padding):
                raise ValueError("incompatible feasible seed")
            x = np.asarray(source["design"], dtype=float)
            if x.shape != (self.ns,) or np.any(x < 1e-9) or np.any(x > 1.):
                raise ValueError("invalid feasible seed design")
        previous_step = np.zeros(self.ns)
        prior_step = np.zeros(self.ns)
        move = np.full(self.ns, .1)
        multipliers = np.zeros(self.nstress+self.nd)
        history = []
        evaluations = 0
        for iteration in range(0, updates, 20):
            fraction = min(1., iteration/max(1, updates-20))
            beta = .1*(5./.1)**fraction
            r = .01*(1e4/.01)**fraction
            penalties = np.r_[np.full(self.nstress, r/self.nstress),
                              np.full(self.nd, r/self.nd)]
            for step in range(min(20, updates-iteration)):
                _, gradient = self.evaluate(x, beta, multipliers, penalties)
                evaluations += 1
                gradient = np.array(gradient, copy=True)
                gradient[((x >= 1.) & (gradient < 0.)) |
                         ((x <= 1e-9) & (gradient > 0.))] = 0.
                norm = np.max(abs(gradient))
                if norm == 0.:
                    continue
                if iteration+step > 1:
                    oscillating = previous_step*prior_step < 0.
                    move = np.where(oscillating, np.maximum(.7*move, .001),
                                    np.minimum(1.1*move, .1))
                old_x = x.copy()
                prior_step = previous_step.copy()
                x = np.clip(x+np.clip(-gradient/norm, -move, move), 1e-9, 1.)
                previous_step = x-old_x
            _, g, metrics = self.evaluate(x, beta, multipliers, penalties, False)
            evaluations += 1
            multipliers = np.maximum(0., multipliers+penalties*g)
            history.append(dict(iteration=iteration+min(20, updates-iteration),
                                beta=beta, penalty=r, **metrics))
        return dict(grid=[int(round((self.ns/.64)**.5))]*2, active_cells=self.ns,
                    evaluation_count=evaluations, update_cap=updates,
                    continuation_updates=updates, stiffness_floor=self.stiffness_floor, method="adaptive_sdm",
                    seed=str(seed) if seed else None, feasible_seed=str(feasible_seed) if feasible_seed else None,
                    stop_reason="pilot_budget", history=history, design=x.tolist())

    def derivative_check(self):
        x = .6+.05*np.sin(np.arange(self.ns)*.3)
        direction = np.cos(np.arange(self.ns)*.4)
        multipliers = np.full(self.nstress+self.nd, .001)
        penalties = np.r_[np.full(self.nstress, 10./self.nstress), np.full(self.nd, 10./self.nd)]
        _, gradient = self.evaluate(x, .5, multipliers, penalties)
        # Larger steps avoid subtractive cancellation in the summed local AL
        # at the source grid. Check two steps to expose truncation error.
        adjoint = gradient @ direction
        errors = []
        for step in (3e-4, 1e-4):
            a = self.evaluate(x+step*direction, .5, multipliers, penalties, False)[0]
            b = self.evaluate(x-step*direction, .5, multipliers, penalties, False)[0]
            fd = (a-b)/(2*step)
            errors.append(abs(fd-adjoint)/max(abs(fd), abs(adjoint), 1e-12))
        error = max(errors)
        if error > 2e-5:
            raise ValueError(f"pilot derivative mismatch {error}")
        return float(error)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", type=int, choices=(20, 40, 80, 160, 200), default=20)
    parser.add_argument("--updates", type=int, choices=(20, 100, 200), default=200)
    parser.add_argument("--stiffness-floor", type=float, choices=(0., 1e-6), default=0.)
    parser.add_argument("--padding", choices=("active", "zero_exterior"), default="active")
    parser.add_argument("--seed", type=Path)
    parser.add_argument("--feasible-seed", type=Path)
    parser.add_argument("--method", choices=("lbfgsb", "sdm"), default="lbfgsb")
    parser.add_argument("--continuation-updates", type=int, choices=(200, 1000), default=1000)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    pilot = Pilot(args.grid, args.stiffness_floor, args.padding)
    error = pilot.derivative_check()
    if (args.seed or args.feasible_seed) and args.method != "sdm":
        parser.error("--seed requires --method sdm")
    result = (pilot.run_sdm(args.updates, args.seed, args.feasible_seed) if args.method == "sdm"
              else pilot.run(args.updates, args.continuation_updates))
    result["directional_relative_error"] = error
    result["padding"] = args.padding
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")

#!/usr/bin/env python3
"""Bounded L-bracket KS pilot with independent stress and displacement loads."""
import argparse
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.linalg import splu
from scipy.special import logsumexp
from scipy.spatial import cKDTree

from l_bracket_stress_reference import LBracket, element_operators, von_mises
from rutsch_feasible_volume_reference import Reference


class SeparateReference(Reference):
    def __init__(self, n, displacement_limit, depth=0, stress_limit=70.,
                 stiffness_floor=1e-6, padding="active"):
        super().__init__(n)
        if not np.isfinite(displacement_limit) or displacement_limit <= 0:
            raise ValueError("positive finite displacement limit required")
        self.displacement_limit = displacement_limit
        if not np.isfinite(stress_limit) or stress_limit <= 0:
            raise ValueError("positive finite stress limit required")
        self.stress_limit = stress_limit
        if stiffness_floor not in (0., 1e-6) or padding not in ("active", "zero_exterior"):
            raise ValueError("unsupported stiffness floor or padding")
        if depth and padding != "active":
            raise ValueError("zero-exterior padding is currently limited to 2D")
        self.stiffness_floor = stiffness_floor
        self.padding = padding
        if padding == "zero_exterior":
            from rutsch_padding_screen import zero_exterior_filter
            self.p.filter = zero_exterior_filter(self.p, n)[0]
        if depth:
            if n != 20 or depth != 2:
                raise ValueError("3D pilot is limited to 20x20x2")
            model = LBracket(n, depth)
            _, _, b, d, unit = element_operators((1/n, 1/n, .2/depth), .3)
            centers = (model.origins+.5)*np.array([1/n, 1/n, .2/depth])
            neighbors = cKDTree(centers).query_ball_point(centers, .015)
            rows, cols, weights = [], [], []
            for i, ids in enumerate(neighbors):
                w = np.maximum(0., .015-np.linalg.norm(centers[ids]-centers[i], axis=1))
                rows.extend([i]*len(ids))
                cols.extend(ids)
                weights.extend(w/w.sum())
            count = len(centers)
            filt = csr_matrix((weights, (rows, cols)), shape=(count, count))
            polygon = np.array([(0., 0.), (1., 0.), (1., .4), (.4, .4), (.4, 1.), (0., 1.)])
            distances = []
            for a, end in zip(polygon, np.roll(polygon, -1, axis=0), strict=True):
                edge = end-a
                t = np.clip((centers[:, :2]-a) @ edge/(edge @ edge), 0., 1.)
                distances.append(np.linalg.norm(centers[:, :2]-a-t[:, None]*edge, axis=1))
            distances.extend((centers[:, 2], .2-centers[:, 2]))
            selected = np.min(distances, axis=0) >= .015
            self.p = SimpleNamespace(model=model, unit=unit, center=b.mean(axis=0),
                constitutive=1e5*d, young=1e5, filter=filt, ns=count,
                stress_cells=selected, nodes=np.setdiff1d(np.arange(0, model.size, 3), model.fixed))
        self.depth = depth

    def evaluate(self, x):
        if self.cached_x is not None and np.array_equal(x, self.cached_x):
            return self.cached
        if self.evaluations >= 200:
            raise RuntimeError("200-state evaluation budget exhausted")
        self.evaluations += 1
        p, m = self.p, self.p.model
        z = p.filter @ x
        t = np.tanh(5*(z-.5))
        rho = 1e-9+(1.-1e-9)*(np.tanh(2.5)+t)/(2*np.tanh(2.5))
        dr = (1.-1e-9)*5*(1-t*t)/(2*np.tanh(2.5))
        modulus = p.young*(self.stiffness_floor+(1.-self.stiffness_floor)*rho**3)
        matrix = coo_matrix(((modulus[:, None, None]*p.unit).ravel(),
                             (m.rows, m.cols)), shape=(m.size, m.size)).tocsc()
        factor = splu(matrix[m.free][:, m.free])
        force_x = np.zeros_like(m.force)
        force_x[0::m.dim] = m.force[1::m.dim]
        states = np.zeros((m.size, 2))
        states[m.free] = factor.solve(np.column_stack((m.force, force_x))[m.free])
        us, ud = states.T
        stress = np.einsum("ab,bi,ci->ca", p.constitutive, p.center, us[m.dofs])
        vm, dvm = von_mises(stress)
        den = .2+.8*rho
        relax = rho/den
        gs = (relax*vm/self.stress_limit-1.)[p.stress_cells]
        nodes = p.nodes if self.depth else p.nodes-1
        # Both signs bound the horizontal displacement magnitude.
        gd = np.r_[ud[nodes]/self.displacement_limit-1., -ud[nodes]/self.displacement_limit-1.]
        ls, ld = logsumexp(40*gs), logsumexp(40*gd)
        ws = np.zeros(p.ns)
        ws[p.stress_cells] = np.exp(40*gs-ls)
        wd = np.exp(40*gd-ld)
        local = np.einsum("c,ca,ab,bi->ci", ws*relax/self.stress_limit, dvm, p.constitutive, p.center)
        rhs = np.zeros((m.size, 2))
        np.add.at(rhs[:, 0], m.dofs.ravel(), local.ravel())
        rhs[nodes, 1] = (wd[:len(nodes)]-wd[len(nodes):])/self.displacement_limit
        adj = np.zeros_like(rhs)
        adj[m.free] = factor.solve(rhs[m.free], trans="T")
        physical = np.empty((p.ns, 3))
        physical[:, 0] = 1./p.ns
        for j in range(2):
            contraction = np.einsum("ci,ij,cj->c", adj[m.dofs, j], p.unit, states[m.dofs, j])
            physical[:, j+1] = -3*p.young*(1.-self.stiffness_floor)*rho**2*contraction
        physical[:, 1] += ws*.2/den**2*vm/self.stress_limit
        gradients = np.asarray(p.filter.T @ (dr[:, None]*physical)).T
        values = np.array([rho.mean(), ls/40, ld/40])
        metrics = dict(volume=float(rho.mean()), stress_utilization=float(gs.max()+1),
                       displacement_utilization=float(gd.max()+1),
                       stress_ks_residual=float(ls/40), displacement_ks_residual=float(ld/40))
        if np.all(values[1:] <= 0.) and (self.best_feasible is None or values[0] < self.best_feasible[0]):
            self.best_feasible = (float(values[0]), x.copy())
        self.cached_x = x.copy()
        self.cached = values, gradients, metrics
        return self.cached


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", type=int, choices=(20, 40), required=True)
    parser.add_argument("--depth", type=int, choices=(0, 2), default=0)
    parser.add_argument("--displacement-limit", type=float, default=.003)
    parser.add_argument("--stress-limit", type=float, default=70.)
    parser.add_argument("--stiffness-floor", type=float, choices=(0., 1e-6), default=1e-6)
    parser.add_argument("--padding", choices=("active", "zero_exterior"), default="active")
    parser.add_argument("--objective-scale", type=float, default=1.)
    parser.add_argument("--seed", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    initial = None
    if args.seed:
        seed = json.loads(args.seed.read_text())
        grid = [args.grid, args.grid, args.depth] if args.depth else args.grid
        if seed["grid"] != grid or seed["stress_case"] != "vertical" or seed["displacement_case"] != "horizontal":
            raise ValueError("incompatible seed")
        initial = seed["design"]
    result = SeparateReference(args.grid, args.displacement_limit, args.depth, args.stress_limit,
                               args.stiffness_floor, args.padding).run(
        initial, args.objective_scale)
    result.update(method="separate_load_slsqp_ks", stress_case="vertical",
                  displacement_case="horizontal", displacement_measure="absolute_horizontal",
                  displacement_limit=args.displacement_limit, stress_limit=args.stress_limit,
                  objective_scale=args.objective_scale, stiffness_floor=args.stiffness_floor,
                  padding=args.padding,
                  ks_feasible=bool(max(result["stress_ks_residual"], result["displacement_ks_residual"]) <= 1e-9))
    if args.depth:
        result["grid"] = [args.grid, args.grid, args.depth]
    if args.seed:
        result["seed"] = str(args.seed)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")

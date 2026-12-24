#!/usr/bin/env python3
"""Bounded quarter-domain Q1 bridge pilot using Zegard–Paulino Fig. 12 geometry."""
import argparse
from functools import lru_cache
import json
import math
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import LinearOperator, cg
from scipy.spatial import cKDTree

from elasticity_3d_q1_reference import _CORNERS, _element_stiffness

SOURCE = "https://doi.org/10.1007/s00158-015-1274-4"
PENALTIES = (1., 2., 3., 3.5, 4., 4.25)


@lru_cache(maxsize=32)
def stiffness(dx, dy, dz):
    return _element_stiffness(dx, dy, dz, .3)


def axis(length, count, extra=()):
    return np.unique(np.round(np.r_[np.linspace(0, length, count+1), extra], 14))


class Bridge:
    def __init__(self, nx=50, ny=10, nz=20):
        # Normalize the published 440×88×88 domain by 88 and take a quarter.
        self.axes = (axis(2.5, nx, [17/88]), axis(.5, ny), axis(1., nz, [1-2/88]))
        x, y, z = self.axes
        self.counts = tuple(len(a)-1 for a in self.axes)
        if min(nx, ny, nz) < 2 or math.prod(self.counts) > 16000:
            raise ValueError("pilot requires at most 16000 cells")
        mx, my, mz = self.counts
        k, j, i = np.indices((mz, my, mx))
        cell = np.stack((i.ravel(), j.ravel(), k.ravel()), axis=1)
        self.widths = np.column_stack([np.diff(a)[cell[:, d]] for d, a in enumerate(self.axes)])
        self.centers = np.column_stack([.5*(a[cell[:, d]]+a[cell[:, d]+1])
                                        for d, a in enumerate(self.axes)])
        self.volumes = self.widths.prod(axis=1)
        self.passive = self.centers[:, 2] > 1-2/88
        self.design = np.flatnonzero(~self.passive)
        centers = self.centers[self.design]
        volumes = self.volumes[self.design]
        radius = 5.28/88
        tree = cKDTree(centers)
        neighbors = tree.sparse_distance_matrix(tree, radius, output_type="coo_matrix")
        weights = coo_matrix(((radius-neighbors.data)*volumes[neighbors.col],
                              (neighbors.row, neighbors.col)), shape=neighbors.shape).tocsr()
        self.filter = diags(1/np.asarray(weights.sum(axis=1)).ravel()) @ weights
        self.volume_gradient = np.asarray(self.filter.T @ volumes).ravel()/volumes.sum()
        nodes = cell[:, None, :] + _CORNERS
        ids = ((nodes[:, :, 2]*(my+1)+nodes[:, :, 1])*(mx+1)+nodes[:, :, 0])
        self.dofs = (3*ids[:, :, None]+np.arange(3)).reshape(-1, 24)
        self.size = 3*(mx+1)*(my+1)*(mz+1)
        widths = np.round(self.widths, 13)
        unique, inverse = np.unique(widths, axis=0, return_inverse=True)
        self.elements = np.array([stiffness(*w) for w in unique])[inverse]
        self.rows = np.repeat(self.dofs, 24, axis=1).ravel()
        self.cols = np.tile(self.dofs, (1, 24)).ravel()
        kk, jj, ii = np.indices((mz+1, my+1, mx+1))
        node = np.stack((ii.ravel(), jj.ravel(), kk.ravel()), axis=1)
        xyz = np.column_stack([a[node[:, d]] for d, a in enumerate(self.axes)])
        fixed = np.zeros((len(node), 3), dtype=bool)
        fixed[node[:, 0] == mx, 0] = True
        fixed[node[:, 1] == my, 1] = True
        fixed[(node[:, 2] == 0) & (xyz[:, 0] <= 17/88+1e-12), :] = True
        self.fixed = np.flatnonzero(fixed.ravel())
        self.free = np.flatnonzero(~fixed.ravel())
        self.rhs = np.zeros(self.size)
        top = np.flatnonzero(cell[:, 2] == mz-1)
        top_nodes = ids[top][:, _CORNERS[:, 2] == 1]
        areas = self.widths[top, 0]*self.widths[top, 1]
        np.add.at(self.rhs, (3*top_nodes+2).ravel(),
                  np.repeat(-.2*areas/4, 4))
        if not np.isclose(self.rhs.sum(), -.25, atol=1e-13):
            raise ValueError("incorrect quarter-domain load")
        self.xyz = xyz

    def evaluate(self, x, penalty):
        rho = np.ones(len(self.volumes))
        rho[self.design] = self.filter @ x
        modulus = 1e-9+(1-1e-9)*rho**penalty
        values = (modulus[:, None, None]*self.elements).ravel()
        matrix = coo_matrix((values, (self.rows, self.cols)), shape=(self.size, self.size)).tocsr()
        reduced = matrix[self.free][:, self.free].tocsr()
        diagonal = reduced.diagonal()
        pre = LinearOperator(reduced.shape, matvec=lambda v: v/diagonal, dtype=float)
        iterations = [0]
        def count(_):
            iterations[0] += 1
        u = np.zeros(self.size)
        u[self.free], info = cg(reduced, self.rhs[self.free], M=pre, rtol=5e-9,
                                atol=0, maxiter=5000, callback=count)
        residual = matrix @ u-self.rhs
        error = np.linalg.norm(residual[self.free])/np.linalg.norm(self.rhs[self.free])
        if info or error > 1e-8 or not np.all(np.isfinite(u)):
            raise ArithmeticError(f"CG failed: {info}, residual {error}")
        energy = np.einsum("bi,bij,bj->b", u[self.dofs], self.elements, u[self.dofs])
        derivative = -(1-1e-9)*penalty*rho[self.design]**(penalty-1)*energy[self.design]
        gradient = np.asarray(self.filter.T @ derivative).ravel()
        volume = np.average(rho[self.design], weights=self.volumes[self.design])
        reaction = np.zeros_like(u)
        reaction[self.fixed] = residual[self.fixed]
        forces = (reaction+self.rhs).reshape(-1, 3)
        balance = np.linalg.norm(forces.sum(axis=0))
        moment = np.linalg.norm(np.cross(self.xyz, forces).sum(axis=0))
        if max(balance, moment) > 1e-7:
            raise ArithmeticError("quarter-domain equilibrium failed")
        return float(self.rhs @ u), gradient, dict(volume=float(volume),
            residual=float(error), force_balance=float(balance), moment_balance=float(moment),
            cg_iterations=iterations[0])

    def update(self, x, gradient):
        lo, hi = 0., 1e12
        for _ in range(100):
            multiplier = (lo+hi)/2
            trial = np.clip(x*np.sqrt(np.maximum(0., -gradient/self.volume_gradient)/multiplier),
                            np.maximum(.001, x-.1), np.minimum(1., x+.1))
            if self.volume_gradient @ trial > .1:
                lo = multiplier
            else:
                hi = multiplier
        return trial


def run(steps):
    if not 1 <= steps <= 10:
        raise ValueError("use 1 to 10 updates per continuation stage")
    problem = Bridge()
    x = np.full(len(problem.design), .1)
    # Check the complete filtered derivative on a nonuniform design.
    rng = np.random.default_rng(6)
    direction = rng.uniform(-1, 1, len(x))
    test = .1+.01*rng.uniform(-1, 1, len(x))
    _, gradient, _ = problem.evaluate(test, 3.)
    h = 1e-5
    fd = (problem.evaluate(test+h*direction, 3.)[0] -
          problem.evaluate(test-h*direction, 3.)[0])/(2*h)
    analytic = float(gradient @ direction)
    gap = abs(fd-analytic)/max(1e-12, abs(fd), abs(analytic))
    if gap > 2e-4:
        raise ArithmeticError(f"filtered gradient mismatch {gap}")
    history = []
    stages = []
    for penalty in PENALTIES:
        change = None
        for step in range(steps+1):
            compliance, gradient, metrics = problem.evaluate(x, penalty)
            history.append(dict(penalty=penalty, stage_update=step, compliance=compliance,
                                design_change=change, **metrics))
            if change is not None and change <= .01:
                break
            if step == steps:
                break
            updated = problem.update(x, gradient)
            change = float(np.max(np.abs(updated-x)))
            x = updated
        stages.append(dict(penalty=penalty, updates=step, final_change=change,
                           stop="change_tolerance" if change <= .01 else "iteration_limit"))
    return dict(source=SOURCE, classification="bounded source-aligned pilot",
                counts=problem.counts, design_cells=len(problem.design),
                passive_volume_fraction=float(problem.volumes[problem.passive].sum()/problem.volumes.sum()),
                filter_radius=5.28/88, filter_nonzeros=problem.filter.nnz,
                source_design_volume_fraction=.1, quarter_applied_force=float(problem.rhs.sum()),
                gradient_relative_error=float(gap), steps_per_stage=steps,
                stages=stages, history=history, final_design=x.tolist())


def verify(record):
    """Reassemble the saved final state and audit the continuation record."""
    problem = Bridge()
    x = np.asarray(record["final_design"])
    if x.shape != (len(problem.design),) or not np.all(np.isfinite(x)) or np.any((x < .001) | (x > 1)):
        raise ValueError("invalid saved design")
    if [stage["penalty"] for stage in record["stages"]] != list(PENALTIES):
        raise ValueError("invalid continuation schedule")
    offset = 0
    for stage in record["stages"]:
        rows = record["history"][offset:offset+stage["updates"]+1]
        if (len(rows) != stage["updates"]+1 or
                [r["stage_update"] for r in rows] != list(range(len(rows))) or
                any(r["penalty"] != stage["penalty"] for r in rows) or
                any(abs(r["volume"]-.1) > 1e-9 or r["residual"] > 1e-8 or
                    max(r["force_balance"], r["moment_balance"]) > 1e-7 for r in rows)):
            raise ValueError("invalid stage history")
        if stage["stop"] == "change_tolerance":
            if rows[-1]["design_change"] > .01:
                raise ValueError("invalid change stop")
        elif stage["stop"] != "iteration_limit" or stage["updates"] != record["steps_per_stage"]:
            raise ValueError("invalid stage stop")
        offset += len(rows)
    if offset != len(record["history"]):
        raise ValueError("unexpected history rows")
    compliance, _, metrics = problem.evaluate(x, PENALTIES[-1])
    last = record["history"][-1]
    if not math.isclose(compliance, last["compliance"], rel_tol=1e-8):
        raise ValueError("final compliance mismatch")
    if abs(metrics["volume"]-.1) > 1e-9:
        raise ValueError("final volume mismatch")
    return dict(compliance=compliance, **metrics)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", type=int, default=1)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if args.verify:
        print(json.dumps(verify(json.loads(args.output.read_text())), indent=2))
    else:
        args.output.write_text(json.dumps(run(args.steps), indent=2, allow_nan=False)+"\n")

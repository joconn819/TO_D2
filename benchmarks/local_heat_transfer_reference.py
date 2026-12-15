#!/usr/bin/env python3
"""Independent 2D Q1 local-refinement and design-transfer fixture."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


class Fixture:
    """A fixed 4×4 design grid with coarse, locally refined, or uniform analysis."""
    def __init__(self, policy):
        if policy not in ('coarse', 'local', 'uniform'):
            raise ValueError('unknown refinement policy')
        self.policy = policy
        self.roles = ['solid' if (i, j) in ((0, 1), (0, 2)) else
                      'void' if (i, j) == (3, 3) else 'design'
                      for j in range(4) for i in range(4)]
        self.active = np.flatnonzero(np.array(self.roles) == 'design')
        self.active_lookup = {int(p): k for k, p in enumerate(self.active)}
        self.cells = []
        for j in range(4):
            for i in range(4):
                split = policy == 'uniform' or (policy == 'local' and i >= 2 and j >= 2)
                width = 1 if split else 2
                for dy in range(0, 2, width):
                    for dx in range(0, 2, width):
                        self.cells.append((2*i+dx, 2*j+dy, width, j*4+i))
        self.nodes = sorted({(x+dx*w, y+dy*w)
                             for x, y, w, _ in self.cells
                             for dy in (0, 1) for dx in (0, 1)})
        node_index = {p: i for i, p in enumerate(self.nodes)}
        # Eliminate hanging vertices by linear interpolation along coarse edges.
        hanging = {}
        for x, y, w, _ in self.cells:
            if w == 2:
                for p, a, b in (((x+1, y), (x, y), (x+2, y)),
                                ((x+1, y+2), (x, y+2), (x+2, y+2)),
                                ((x, y+1), (x, y), (x, y+2)),
                                ((x+2, y+1), (x+2, y), (x+2, y+2))):
                    if p in node_index:
                        hanging[p] = (a, b)
        masters = [p for p in self.nodes if p not in hanging]
        master_index = {p: i for i, p in enumerate(masters)}
        rows, cols, values = [], [], []
        for p, row in node_index.items():
            targets = hanging.get(p, (p,))
            for target in targets:
                rows.append(row)
                cols.append(master_index[target])
                values.append(1 / len(targets))
        self.prolongation = coo_matrix((values, (rows, cols)),
                                       shape=(len(self.nodes), len(masters))).tocsr()
        self.fixed = np.array([i for i, (x, _) in enumerate(masters) if x == 0])
        self.free = np.setdiff1d(np.arange(len(masters)), self.fixed)
        self.element_data = []
        for x, y, w, parent in self.cells:
            ids = [node_index[(x+dx*w, y+dy*w)] for dy in (0, 1) for dx in (0, 1)]
            h = w / 8
            ke = np.zeros((4, 4))
            for xi in (.5-.5/np.sqrt(3), .5+.5/np.sqrt(3)):
                for eta in (.5-.5/np.sqrt(3), .5+.5/np.sqrt(3)):
                    grad = np.array([[-(1-eta), -(1-xi)], [1-eta, -xi],
                                     [-eta, 1-xi], [eta, xi]]) / h
                    ke += grad @ grad.T * h*h/4
            self.element_data.append((ids, parent, h*h, ke, x == 0))

        # Physical radius on the unchanged design grid, with active cells only.
        centers = np.array([(p % 4 / 4 + .125, p // 4 / 4 + .125)
                            for p in self.active])
        distance = np.linalg.norm(centers[:, None] - centers[None, :], axis=2)
        weights = np.maximum(.38 - distance, 0)
        self.filter = weights / weights.sum(axis=1)[:, None]
        self.identity = hashlib.sha256(json.dumps(
            {'version': 1, 'roles': self.roles, 'filter_radius': .38,
             'policy': policy}, sort_keys=True).encode()).hexdigest()

    def evaluate(self, design):
        design = np.asarray(design, dtype=float)
        if design.shape != self.active.shape or np.any(~np.isfinite(design)) or np.any(design < .001) or np.any(design > 1):
            raise ValueError('invalid design')
        rho = self.filter @ design
        rows, cols, values = [], [], []
        rhs = np.zeros(len(self.nodes))
        for ids, parent, area, ke, _ in self.element_data:
            role = self.roles[parent]
            r = rho[self.active_lookup[parent]] if role == 'design' else (1. if role == 'solid' else 0.)
            conductivity = .001 + .999 * r**3
            rows.extend(np.repeat(ids, 4))
            cols.extend(np.tile(ids, 4))
            values.extend((conductivity * ke).ravel())
            np.add.at(rhs, ids, area / 4)
        full = coo_matrix((values, (rows, cols)), shape=(len(rhs), len(rhs))).tocsr()
        p = self.prolongation
        matrix, load = (p.T @ full @ p).tocsr(), p.T @ rhs
        temperature = np.zeros(matrix.shape[0])
        temperature[self.free] = spsolve(matrix[self.free][:, self.free], load[self.free])
        field = p @ temperature
        gradient = np.zeros(len(self.active))
        volume = 0.
        for ids, parent, area, ke, _ in self.element_data:
            if self.roles[parent] == 'design':
                k = self.active_lookup[parent]
                local = field[ids]
                gradient[k] -= 3 * .999 * rho[k]**2 * (local @ ke @ local)
                volume += area * rho[k]
        residual = matrix @ temperature - load
        active_area = len(self.active) / 16
        role_area = {role: sum(area for _, parent, area, _, _ in self.element_data
                               if self.roles[parent] == role)
                     for role in ('design', 'solid', 'void')}
        return {'compliance': float(load @ temperature), 'volume': volume / active_area,
                'free_residual': float(np.linalg.norm(residual[self.free]) / np.linalg.norm(load[self.free])),
                'balance_error': float(abs(residual[self.fixed].sum() + load.sum())),
                'analysis_cells': len(self.cells), 'design_cells': len(self.active),
                'role_area': role_area,
                'hanging_nodes': len(self.nodes) - matrix.shape[0],
                'sink_length': sum(np.sqrt(area) for _, _, area, _, sink in self.element_data if sink)}, \
               self.filter.T @ gradient

    def step(self, design):
        metrics, gradient = self.evaluate(design)
        scale = max(np.max(np.abs(gradient)), 1e-30)
        trial = design - .05 * gradient / scale
        volume_gradient = self.filter.T @ np.full(len(design), 1 / len(design))
        lo, hi = -100., 100.
        for _ in range(100):
            mid = (lo + hi) / 2
            candidate = np.clip(trial - mid * volume_gradient, .001, 1.)
            if volume_gradient @ candidate > .4:
                lo = mid
            else:
                hi = mid
        return np.clip(trial - hi * volume_gradient, .001, 1.)


def quadratic_reference(design):
    """Independent tensor-product Q2 solve on the 4x4 analysis grid."""
    fixture = Fixture('coarse')
    rho = fixture.filter @ design
    points, weights = np.polynomial.legendre.leggauss(3)
    points, weights = (points + 1)/2, weights/2
    stiffness = np.zeros((9, 9))
    load = np.zeros(9)

    def basis(t):
        return (np.array([2*(t-.5)*(t-1), 4*t*(1-t), 2*t*(t-.5)]),
                np.array([4*t-3, 4-8*t, 4*t-1]))

    for x, wx in zip(points, weights):
        for y, wy in zip(points, weights):
            bx, dx = basis(x)
            by, dy = basis(y)
            shape = np.kron(by, bx)
            gradient = np.stack((4*np.kron(by, dx), 4*np.kron(dy, bx)), axis=1)
            weight = wx*wy/16
            stiffness += gradient @ gradient.T * weight
            load += shape * weight
    rows, cols, values = [], [], []
    rhs = np.zeros(81)
    for j in range(4):
        for i in range(4):
            parent = j*4+i
            role = fixture.roles[parent]
            r = (rho[fixture.active_lookup[parent]] if role == 'design'
                 else 1. if role == 'solid' else 0.)
            ids = [(2*j+b)*9+2*i+a for b in range(3) for a in range(3)]
            rows.extend(np.repeat(ids, 9))
            cols.extend(np.tile(ids, 9))
            values.extend(((.001+.999*r**3)*stiffness).ravel())
            np.add.at(rhs, ids, load)
    matrix = coo_matrix((values, (rows, cols)), shape=(81, 81)).tocsr()
    free = np.array([i for i in range(81) if i % 9 != 0])
    temperature = np.zeros(81)
    temperature[free] = spsolve(matrix[free][:, free], rhs[free])
    return float(rhs @ temperature)


def run():
    coarse, local, uniform = (Fixture(p) for p in ('coarse', 'local', 'uniform'))
    x = .4 + .03 * np.sin(np.arange(len(coarse.active)) * .7)
    before, _ = coarse.evaluate(x)
    after, gradient = local.evaluate(x)
    fine, _ = uniform.evaluate(x)
    direction = np.cos(np.arange(len(x)) * .7)
    h = 1e-6
    fd = (local.evaluate(x+h*direction)[0]['compliance'] -
          local.evaluate(x-h*direction)[0]['compliance']) / (2*h)
    analytic = float(gradient @ direction)
    # Checkpoint at the refinement boundary, including both mesh identities.
    first = coarse.step(x)
    checkpoint = json.dumps({'version': 1, 'iteration': 1, 'design': first.tolist(),
                             'source_identity': coarse.identity,
                             'target_identity': local.identity}, sort_keys=True)
    restored = json.loads(checkpoint)
    if restored['target_identity'] != local.identity or restored['source_identity'] != coarse.identity:
        raise ValueError('checkpoint identity mismatch')
    uninterrupted = local.step(local.step(first))
    replayed = local.step(local.step(np.array(restored['design'])))
    return {'coarse': before, 'local': after, 'uniform': fine,
            'quadratic': {'compliance': quadratic_reference(x), 'dofs': 81},
            'directional_finite_difference': fd, 'directional_adjoint': analytic,
            'directional_relative_error': abs(fd-analytic) / max(abs(fd), abs(analytic), 1e-12),
            'checkpoint_replay_max_error': float(np.max(np.abs(uninterrupted-replayed))),
            'checkpoint': restored,
            'filter_radius': .38, 'local_identity': local.identity}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    result = run()
    content = json.dumps(result, indent=2) + '\n'
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(content)
    print(content, end='')
    if result['directional_relative_error'] > 1e-5 or result['checkpoint_replay_max_error'] != 0:
        raise SystemExit('local transfer fixture failed')
    for rung in ('coarse', 'local', 'uniform'):
        if result[rung]['free_residual'] > 1e-9 or result[rung]['balance_error'] > 1e-9 or abs(result[rung]['sink_length'] - 1) > 1e-12:
            raise SystemExit('local transfer equilibrium or boundary check failed')
        if result[rung]['role_area'] != {'design': 13/16, 'solid': 2/16, 'void': 1/16}:
            raise SystemExit('local transfer role check failed')
        if abs(result[rung]['volume'] - result['coarse']['volume']) > 1e-12:
            raise SystemExit('local transfer volume check failed')


if __name__ == '__main__':
    main()

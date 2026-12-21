#!/usr/bin/env python3
"""Check scheduled elasticity regularization through two OC updates."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.optimize import brentq
from multiload_cantilever_reference import read_density_vtu, solve_load_case
from worst_case_elasticity_2d import filter_matrix, oc_update, relative_error
from regularization_sweep import unit_penalty

ROOT = Path(__file__).resolve().parents[1]


def penalty_gradient(rho, spacing, method, length, weight):
    volume = np.prod(spacing)
    grad = np.zeros_like(rho)
    if method in ('double_well', 'phase_field'):
        grad += weight*volume/length * 2*rho*(1-rho)*(1-2*rho)
    if method in ('gradient', 'phase_field'):
        for axis, step in enumerate(reversed(spacing)):
            delta = np.diff(rho, axis=axis) * weight*length*volume / step**2
            low = [slice(None)]*rho.ndim
            high = [slice(None)]*rho.ndim
            low[axis], high[axis] = slice(None, -1), slice(1, None)
            grad[tuple(low)] -= delta
            grad[tuple(high)] += delta
    return grad


def run(executable, backend, method, projected):
    case = json.loads((ROOT/'cases/elasticity-domain-regions-2d.json').read_text())
    del case['domain_regions']
    case['name'] = 'regularization-gradient'
    opt = case['optimization']
    opt.update(iterations=2, regularization_type=method, regularization_weight=.01,
               regularization_weight_final=.03, regularization_continuation_iterations=2,
               regularization_length_scale=.2)
    if projected:
        opt.update(design_filter='three_field_projected', projection_mode='robust_three_field',
                   projection_threshold=.5, projection_threshold_offset=.1,
                   projection_beta=2., projection_beta_final=2.,
                   projection_beta_continuation_iterations=0)
    mesh = case['mesh']
    nx, ny = mesh['nx'], mesh['ny']
    spacing = [mesh['width']/nx, mesh['height']/ny]
    w, area = filter_matrix(case)
    fraction, move = opt['volume_fraction'], opt['move_limit']
    target = fraction*mesh['width']*mesh['height']
    beta = 2.

    def projection(z, eta):
        return (np.tanh(beta*eta)+np.tanh(beta*(z-eta))) / (
            np.tanh(beta*eta)+np.tanh(beta*(1-eta)))

    def derivative(z, eta):
        return beta*(1-np.tanh(beta*(z-eta))**2) / (
            np.tanh(beta*eta)+np.tanh(beta*(1-eta)))

    def field(x, eta):
        z = w @ x
        return (projection(z, eta) if projected else z).reshape(ny, nx)

    def volume(x):
        return float(field(x, .4).sum()*area)

    def correct(base, previous, limit):
        lo, hi = np.maximum(.001, previous-limit), np.minimum(1., previous+limit)
        trial = lambda shift: np.clip(base+shift, lo, hi)
        shift = brentq(lambda t: volume(trial(t))-target, -2., 2., xtol=1e-14)
        return trial(shift)

    def objective(x, weight, gradients=False):
        rho = field(x, .6)
        result = solve_load_case(case, case['load'], rho, return_gradient=gradients)
        reported = field(x, .5)
        value = result['compliance'] + weight*unit_penalty(reported, spacing, method, .2)
        if not gradients:
            return value
        z = w @ x
        compliance_grad = result['gradient'].ravel()
        reg_grad = penalty_gradient(reported, spacing, method, .2, weight).ravel()
        volume_grad = np.full(x.size, area)
        if projected:
            compliance_grad = compliance_grad * derivative(z, .6)
            reg_grad = reg_grad * derivative(z, .5)
            volume_grad = volume_grad * derivative(z, .4)
        return value, w.T @ (compliance_grad + reg_grad), w.T @ volume_grad

    x = np.full(nx*ny, fraction)
    if projected:
        x = correct(x, x, mesh['width']*mesh['height'])
    max_fd_error = 0.
    for iteration, weight in enumerate((.01, .02)):
        value, gradient, vg = objective(x, weight, True)
        direction = np.random.default_rng(50+iteration).normal(size=x.size)
        direction /= np.linalg.norm(direction)
        h = 1e-5
        fd = (objective(x+h*direction, weight)-objective(x-h*direction, weight))/(2*h)
        max_fd_error = max(max_fd_error, relative_error(gradient @ direction, fd))
        linear_target = target - (volume(x)-x @ vg) if projected else target
        updated = oc_update(x, gradient, vg, fraction, move, linear_target)
        x = correct(updated, x, move) if projected else updated
    env = os.environ.copy()
    env.update(OMP_NUM_THREADS='1', DEAL_II_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
               KOKKOS_NUM_THREADS='1')
    env['LD_LIBRARY_PATH'] = '/home/justin/.local/cuda-13.3/lib64:' + env.get('LD_LIBRARY_PATH', '')
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        path = folder/'case.json'
        path.write_text(json.dumps(case))
        subprocess.run(['python3', str(ROOT/'tools/topd2.py'), 'run', str(path),
                        '--executable', str(executable.resolve()), '--backend', backend,
                        '--output-dir', tmp], env=env, check=True, capture_output=True, timeout=60)
        summary = json.loads(next(folder.glob('*.optimization.json')).read_text())
        actual = read_density_vtu(next(folder.glob('*.vtu')), case)
    errors = dict(backend=backend, method=method, projected=projected,
                  gradient_fd_relative_error=max_fd_error,
                  density_max_error=float(np.max(np.abs(actual-field(x, .5)))),
                  final_objective_relative_error=relative_error(summary['final_objective'], objective(x, .03)),
                  volume_error=abs(summary['volume_fraction']-fraction))
    assert max_fd_error < 3e-5 and errors['density_max_error'] < 2e-6, errors
    assert errors['final_objective_relative_error'] < 1e-6 and errors['volume_error'] < 1e-9, errors
    return errors


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--serial', type=Path, required=True)
    parser.add_argument('--cuda', type=Path)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    rows = [run(exe, backend, method, projected)
            for backend, exe in [('serial', args.serial), ('cuda', args.cuda)] if exe
            for method in ('gradient', 'double_well', 'phase_field') for projected in (False, True)]
    report = json.dumps(rows, indent=2)+'\n'
    if args.output:
        args.output.write_text(report)
    print(report, end='')

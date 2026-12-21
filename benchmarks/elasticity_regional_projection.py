#!/usr/bin/env python3
"""Check the regional projected map and its first native OC update."""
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

ROOT = Path(__file__).resolve().parents[1]


def run(executable, backend):
    case_path = ROOT / 'cases/elasticity-regional-projection-2d.json'
    case = json.loads(case_path.read_text())
    opt, mesh = case['optimization'], case['mesh']
    nx, ny = mesh['nx'], mesh['ny']
    w, area = filter_matrix(case)
    xx, yy = np.meshgrid((np.arange(nx)+.5)*mesh['width']/nx,
                         (np.arange(ny)+.5)*mesh['height']/ny)
    active = np.ones((ny, nx), dtype=bool)
    fixed = np.full((ny, nx), opt['minimum_density'])
    for region in case['domain_regions']:
        b = region['bounds']
        mask = ((xx >= b['x'][0]) & (xx < b['x'][1]) &
                (yy >= b['y'][0]) & (yy < b['y'][1]))
        active[mask] = False
        fixed[mask] = 1. if region['role'] == 'nondesign_solid' else opt['minimum_density']
    active = active.ravel()
    fixed = fixed.ravel()
    beta = opt['projection_beta']
    fraction = opt['volume_fraction']
    target = fraction * active.sum() * area

    def project(z, eta):
        return (np.tanh(beta*eta)+np.tanh(beta*(z-eta))) / (
            np.tanh(beta*eta)+np.tanh(beta*(1-eta)))

    def derivative(z, eta):
        return beta*(1-np.tanh(beta*(z-eta))**2) / (
            np.tanh(beta*eta)+np.tanh(beta*(1-eta)))

    def filtered(x):
        full = fixed.copy()
        full[active] = x
        return w @ full

    def physical(x, eta):
        rho = project(filtered(x), eta)
        rho[~active] = fixed[~active]
        return rho.reshape(ny, nx)

    def volume(x):
        return float(physical(x, .4).ravel()[active].sum()*area)

    def correct(base, previous, move):
        lo = np.maximum(opt['minimum_density'], previous-move)
        hi = np.minimum(1., previous+move)
        trial = lambda shift: np.clip(base+shift, lo, hi)
        shift = brentq(lambda t: volume(trial(t))-target, -2., 2., xtol=1e-14)
        return trial(shift)

    def response(x, gradient=False):
        return solve_load_case(case, case['load'], physical(x, .6), return_gradient=gradient)

    x = correct(np.full(active.sum(), fraction), np.full(active.sum(), fraction),
                mesh['width']*mesh['height'])
    r = response(x, True)
    z = filtered(x)
    pg = r['gradient'].ravel().copy()
    pg[~active] = 0
    gradient = (w.T @ (pg * derivative(z, .6)))[active]
    vg = (w.T @ (active * area * derivative(z, .4)))[active]
    direction = np.random.default_rng(41).normal(size=x.size)
    direction /= np.linalg.norm(direction)
    h = 1e-5
    fd = (response(x+h*direction)['compliance']-response(x-h*direction)['compliance'])/(2*h)
    vfd = (volume(x+h*direction)-volume(x-h*direction))/(2*h)
    target_linear = target - (volume(x)-x @ vg)
    updated = oc_update(x, gradient, vg, fraction, opt['move_limit'], target_linear)
    updated = correct(updated, x, opt['move_limit'])
    env = os.environ.copy()
    env.update(OMP_NUM_THREADS='1', DEAL_II_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
               KOKKOS_NUM_THREADS='1')
    env['LD_LIBRARY_PATH'] = '/home/justin/.local/cuda-13.3/lib64:' + env.get('LD_LIBRARY_PATH', '')
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run(['python3', str(ROOT/'tools/topd2.py'), 'run', str(case_path),
                        '--executable', str(executable.resolve()), '--backend', backend,
                        '--output-dir', tmp], env=env, check=True, capture_output=True)
        folder = Path(tmp)
        summary = json.loads(next(folder.glob('*.optimization.json')).read_text())
        actual = read_density_vtu(next(folder.glob('*.vtu')), case)
    final = response(updated)['compliance']
    errors = dict(backend=backend,
        objective_gradient_fd_relative_error=relative_error(gradient @ direction, fd),
        volume_gradient_fd_relative_error=relative_error(vg @ direction, vfd),
        initial_relative_error=relative_error(summary['initial_objective'], r['compliance']),
        final_relative_error=relative_error(summary['final_objective'], final),
        density_max_error=float(np.max(np.abs(actual-physical(updated, .5)))),
        volume_error=abs(summary['volume_fraction']-fraction))
    assert errors['objective_gradient_fd_relative_error'] < 3e-5, errors
    assert errors['volume_gradient_fd_relative_error'] < 3e-5, errors
    assert errors['initial_relative_error'] < 1e-7 and errors['final_relative_error'] < 1e-6, errors
    assert errors['density_max_error'] < 2e-6 and errors['volume_error'] < 1e-9, errors
    return errors


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--serial', type=Path, required=True)
    parser.add_argument('--cuda', type=Path)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    rows = [run(exe, backend) for backend, exe in
            [('serial', args.serial), ('cuda', args.cuda)] if exe]
    report = json.dumps(rows, indent=2)+'\n'
    if args.output:
        args.output.write_text(report)
    print(report, end='')

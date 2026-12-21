#!/usr/bin/env python3
"""Verify the aligned Cartesian body-force grid against independent Q1 assembly."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from multiload_cantilever_reference import read_density_vtu, solve_load_case
from worst_case_elasticity_2d import filter_matrix, oc_update, relative_error

ROOT = Path(__file__).resolve().parents[1]


def run(executable, backend):
    path = ROOT/'cases/elasticity-sampled-body-force-2d.json'
    case = json.loads(path.read_text())
    grid = json.loads((path.parent/case['load']['sampled_body_force']).read_text())
    load = dict(case['load'], patch=dict(center_y=.5, width_y=.2), body_force=grid)
    w, area = filter_matrix(case)
    nx, ny = case['mesh']['nx'], case['mesh']['ny']
    fraction = case['optimization']['volume_fraction']
    x = np.full(nx*ny, fraction)
    field = lambda a: (w @ a).reshape(ny, nx)
    response = lambda a, grad=False: solve_load_case(
        case, load, field(a), return_gradient=grad)
    initial = response(x, True)
    gradient = w.T @ initial['gradient'].ravel()
    vg = w.T @ np.full(x.size, area)
    direction = np.random.default_rng(17).normal(size=x.size)
    direction /= np.linalg.norm(direction)
    h = 1e-5
    fd = (response(x+h*direction)['compliance']-response(x-h*direction)['compliance'])/(2*h)
    updated = oc_update(x, gradient, vg, fraction, case['optimization']['move_limit'])
    env = os.environ.copy()
    env.update(OMP_NUM_THREADS='1', DEAL_II_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
               KOKKOS_NUM_THREADS='1')
    env['LD_LIBRARY_PATH'] = '/home/justin/.local/cuda-13.3/lib64:' + env.get('LD_LIBRARY_PATH', '')
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        subprocess.run(['python3', str(ROOT/'tools/topd2.py'), 'run', str(path),
                        '--executable', str(executable.resolve()), '--backend', backend,
                        '--output-dir', tmp], check=True, capture_output=True, env=env, timeout=60)
        summary = json.loads(next(folder.glob('*.optimization.json')).read_text())
        actual = read_density_vtu(next(folder.glob('*.vtu')), case)
        assert (folder/(case['name']+'.body-force.json')).is_file()
    final = solve_load_case(case, load, actual)
    expected_vertical = float(np.asarray(grid['values']).reshape(
        grid['ny'], grid['nx'], 2)[:, :, 1].mean()) * case['mesh']['width'] * case['mesh']['height']
    # The fixture has a bilinear field, whose rectangle integral is its nodal mean.
    errors = dict(backend=backend,
        gradient_fd_relative_error=relative_error(gradient @ direction, fd),
        initial_relative_error=relative_error(summary['initial_objective'], initial['compliance']),
        final_relative_error=relative_error(summary['final_objective'], final['compliance']),
        density_max_error=float(np.max(np.abs(actual-field(updated)))),
        vertical_resultant_error=abs(initial['applied_vertical_force']-expected_vertical))
    assert errors['gradient_fd_relative_error'] < 3e-5, errors
    assert errors['initial_relative_error'] < 1e-7 and errors['final_relative_error'] < 1e-6, errors
    assert errors['density_max_error'] < 2e-6 and errors['vertical_resultant_error'] < 1e-12, errors
    return errors


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--serial', type=Path, required=True)
    parser.add_argument('--cuda', type=Path)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    rows = [run(exe, backend) for backend, exe in [('serial', args.serial), ('cuda', args.cuda)] if exe]
    report = json.dumps(rows, indent=2)+'\n'
    if args.output:
        args.output.write_text(report)
    print(report, end='')

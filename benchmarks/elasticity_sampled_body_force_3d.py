#!/usr/bin/env python3
"""Check a trilinear body-force grid against independent 3D Q1 solves."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from elasticity_3d_q1_reference import solve

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'realization'))
from density_grid_3d import read_vtu_density_3d


def run(executable, backend):
    path = ROOT/'cases/elasticity-sampled-body-force-3d.json'
    case = json.loads(path.read_text())
    grid = json.loads((path.parent/case['load']['sampled_body_force']).read_text())
    case['load']['body_force'] = grid
    mesh = case['mesh']
    shape = (mesh['nz'], mesh['ny'], mesh['nx'])
    initial = solve(case, np.full(shape, case['optimization']['volume_fraction']))
    values = np.asarray(grid['values']).reshape(grid['nz'], grid['ny'], grid['nx'], 3)
    weights = [np.ones(grid['n'+a]) for a in ('z', 'y', 'x')]
    for w in weights:
        w[[0, -1]] = .5
        w /= w.sum()
    resultant = np.einsum('i,j,k,ijkc->c', *weights, values) * (
        mesh['width']*mesh['height']*mesh['depth'])
    env = os.environ.copy()
    env.update(OMP_NUM_THREADS='1', DEAL_II_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
               KOKKOS_NUM_THREADS='1')
    env['LD_LIBRARY_PATH'] = '/home/justin/.local/cuda-13.3/lib64:' + env.get('LD_LIBRARY_PATH', '')
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        subprocess.run(['python3', str(ROOT/'tools/topd2.py'), 'run', str(path),
                        '--executable', str(executable.resolve()), '--backend', backend,
                        '--output-dir', tmp], env=env, check=True, capture_output=True, timeout=60)
        summary = json.loads(next(folder.glob('*.optimization.json')).read_text())
        actual = np.asarray(read_vtu_density_3d(next(folder.glob('*.vtu'))).density)
        assert (folder/(case['name']+'.body-force.json')).is_file()
    final = solve(case, actual)
    errors = dict(backend=backend,
        initial_relative_error=abs(summary['initial_objective']-initial['compliance'])/initial['compliance'],
        final_relative_error=abs(summary['final_objective']-final['compliance'])/final['compliance'],
        resultant_error=float(np.linalg.norm(np.asarray(initial['applied_force_xyz'])-resultant)),
        reference_force_imbalance=final['relative_force_imbalance'],
        reference_moment_imbalance=final['relative_moment_imbalance'])
    assert errors['initial_relative_error'] < 1e-7 and errors['final_relative_error'] < 1e-6, errors
    assert errors['resultant_error'] < 1e-12, errors
    assert max(errors['reference_force_imbalance'], errors['reference_moment_imbalance']) < 1e-8, errors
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

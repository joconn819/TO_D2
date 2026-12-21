#!/usr/bin/env python3
"""Verify a global bilinear force on the imported true-notch bracket."""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from l_bracket_stress_reference import LBracket

ROOT = Path(__file__).resolve().parents[1]


def run(executable, backend):
    path = ROOT/'cases/l-bracket-sampled-body-force-2d.json'
    case = json.loads(path.read_text())
    grid = json.loads((path.parent/case['load']['sampled_body_force']).read_text())
    field = RegularGridInterpolator(([0., 1.], [0., 1.]),
                                    np.asarray(grid['values']).reshape(2, 2, 2))
    model = LBracket(20)
    traction = model.force.copy()
    body = np.zeros(model.size)
    corners = np.array([[0, 0], [1, 0], [0, 1], [1, 1]])
    gauss = .5 + np.array([-1., 1.])/(2*np.sqrt(3))
    for cell, origin in enumerate(model.origins):
        local = np.zeros((4, 2))
        for x in gauss:
            for y in gauss:
                point = (origin + [x, y])/20
                force = field((point[1], point[0]))
                shape = np.prod(np.where(corners, [x, y], 1-np.array([x, y])), axis=1)
                local += shape[:, None]*force[None, :]/(4*20**2)
        np.add.at(body, model.dofs[cell], local.ravel())
    model.force = traction + body
    expected = np.zeros(2)
    for lo, hi in (([0., 0.], [.4, 1.]), ([.4, 0.], [1., .4])):
        lo, hi = np.array(lo), np.array(hi)
        x, y = (lo+hi)/2
        expected += np.prod(hi-lo)*field((y, x))
    actual_resultant = np.array([body[c::2].sum() for c in range(2)])

    def compliance(rho):
        factor = .001 + .999*np.asarray(rho)**3
        values = (factor[:, None, None]*model.ke[None, :, :]).ravel()
        matrix = coo_matrix((values, (model.rows, model.cols)),
                            shape=(model.size, model.size)).tocsc()
        u = np.zeros(model.size)
        u[model.free] = splu(matrix[model.free][:, model.free]).solve(model.force[model.free])
        return float(model.force @ u)

    initial = compliance(np.full(len(model.dofs), .4))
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
        with next(folder.glob('*.density.csv')).open() as f:
            density = [float(row['density']) for row in csv.DictReader(f)]
        with next(folder.glob('*.cell-centers.csv')).open() as f:
            centers = [(float(row['x_center']), float(row['y_center'])) for row in csv.DictReader(f)]
    indices = {tuple(origin): i for i, origin in enumerate(model.origins)}
    ordered = np.empty(len(model.dofs))
    for center, rho in zip(centers, density):
        ordered[indices[tuple(np.floor(np.asarray(center)*20).astype(int))]] = rho
    final = compliance(ordered)
    errors = dict(backend=backend,
        initial_relative_error=abs(summary['initial_compliance']-initial)/initial,
        final_relative_error=abs(summary['final_compliance']-final)/final,
        body_resultant_error=float(np.linalg.norm(actual_resultant-expected)))
    assert errors['initial_relative_error'] < 1e-7 and errors['final_relative_error'] < 1e-7, errors
    assert errors['body_resultant_error'] < 1e-12, errors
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

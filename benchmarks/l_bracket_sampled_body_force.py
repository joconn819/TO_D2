#!/usr/bin/env python3
"""Verify global and piecewise bilinear forces on the imported true-notch bracket."""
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


def run(executable, backend, path):
    case = json.loads(path.read_text())
    grid = json.loads((path.parent/case['load']['sampled_body_force']).read_text())
    x_knots = np.linspace(0., 1., grid['nx'])
    y_knots = np.linspace(0., 1., grid['ny'])
    field = RegularGridInterpolator((y_knots, x_knots),
                                    np.asarray(grid['values']).reshape(len(y_knots), len(x_knots), 2))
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
    # Integrate each clipped interpolation patch at its midpoint.
    # This is exact for a bilinear vector field on a rectangle.
    xs = np.unique(np.append(x_knots, .4))
    ys = np.unique(np.append(y_knots, .4))
    for x0, x1 in zip(xs, xs[1:]):
        for y0, y1 in zip(ys, ys[1:]):
            if x0 >= .4 and y0 >= .4:
                continue
            expected += (x1-x0)*(y1-y0)*field(((y0+y1)/2, (x0+x1)/2))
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
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        subprocess.run(['python3', str(ROOT/'tools/topd2.py'), 'run', str(path),
                        '--executable', str(executable.resolve()), '--backend', backend,
                        '--output-dir', tmp], env=env, check=True, capture_output=True, timeout=60)
        summary = json.loads(next(folder.glob('*.optimization.json')).read_text())
        resolved = json.loads(next(folder.glob('*.resolved.json')).read_text())
        assert json.loads((folder/resolved['load']['sampled_body_force']).read_text()) == grid
        assert abs(summary['applied_vertical_resultant']+1.) < 1e-12
        assert abs(summary['final_active_volume_fraction']-.4) < 1e-9
        with next(folder.glob('*.density.csv')).open() as f:
            density = [float(row['density']) for row in csv.DictReader(f)]
        with next(folder.glob('*.cell-centers.csv')).open() as f:
            centers = [(float(row['x_center']), float(row['y_center'])) for row in csv.DictReader(f)]
    indices = {tuple(origin): i for i, origin in enumerate(model.origins)}
    ordered = np.empty(len(model.dofs))
    for center, rho in zip(centers, density):
        ordered[indices[tuple(np.floor(np.asarray(center)*20).astype(int))]] = rho
    final = compliance(ordered)
    errors = dict(backend=backend, case=case['name'], body_resultant=expected.tolist(),
        initial_compliance=initial, final_compliance=final,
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
    rows = [run(exe, backend, ROOT/f'cases/l-bracket-{kind}-body-force-2d.json')
            for kind in ('sampled', 'piecewise')
            for backend, exe in [('serial', args.serial), ('cuda', args.cuda)] if exe]
    report = json.dumps(rows, indent=2)+'\n'
    if args.output:
        args.output.write_text(report)
    print(report, end='')

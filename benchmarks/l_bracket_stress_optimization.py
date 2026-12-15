#!/usr/bin/env python3
"""Bounded independent L-bracket compliance optimization with a KS stress limit."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.sparse import coo_matrix, diags
from scipy.spatial import cKDTree

from l_bracket_stress_reference import LBracket


def density_filter(model, n, nz, radius=.075):
    spacing = np.array([1/n, 1/n] + ([.2/nz] if nz else []))
    centers = (model.origins + .5) * spacing
    tree = cKDTree(centers)
    distances = tree.sparse_distance_matrix(tree, radius, output_type='coo_matrix')
    weights = np.maximum(radius - distances.data, 0)
    h = coo_matrix((weights, (distances.row, distances.col)),
                   shape=distances.shape).tocsr()
    h = diags(1 / np.asarray(h.sum(axis=1)).ravel()) @ h
    return centers, h


def optimize(n, nz, iterations=80, density_output=None, extruded_design=False):
    model = LBracket(n, nz)
    radius = .075
    centers, h = density_filter(model, n, nz, radius)
    from scipy.sparse import csr_matrix
    if nz and extruded_design:
        _, inverse = np.unique(model.origins[:, :2], axis=0, return_inverse=True)
        mapping = csr_matrix((np.ones(len(inverse)), (np.arange(len(inverse)), inverse)))
    else:
        from scipy.sparse import eye
        mapping = eye(len(centers), format='csr')
    count = mapping.shape[1]
    start = np.full(count, .4)
    initial, _, _ = model.evaluate(h @ (mapping @ start))
    compliance_scale, stress_limit = initial['compliance'], initial['ks']
    last_x, last = None, None

    def evaluate(x):
        nonlocal last_x, last
        if last_x is None or not np.array_equal(x, last_x):
            rho = h @ (mapping @ x)
            metrics, stress_gradient, compliance_gradient = model.evaluate(rho)
            last = (metrics, float(np.mean(rho)),
                    np.asarray(mapping.T @ (h.T @ stress_gradient)),
                    np.asarray(mapping.T @ (h.T @ compliance_gradient)))
            last_x = x.copy()
        return last

    volume_gradient = np.asarray(mapping.T @ (h.T @ np.full(len(centers), 1/len(centers))))
    trace = []

    def record(x):
        metrics, volume, _, _ = evaluate(x)
        trace.append({'compliance': metrics['compliance'], 'ks': metrics['ks'],
                      'volume': volume})

    record(start)
    result = minimize(
        lambda x: evaluate(x)[0]['compliance'] / compliance_scale,
        start, jac=lambda x: evaluate(x)[3] / compliance_scale,
        method='SLSQP', bounds=[(.001, 1.)] * count,
        constraints=[
            {'type': 'ineq', 'fun': lambda x: .4 - evaluate(x)[1],
             'jac': lambda x: -volume_gradient},
            {'type': 'ineq', 'fun': lambda x: 1 - evaluate(x)[0]['ks'] / stress_limit,
             'jac': lambda x: -evaluate(x)[2] / stress_limit},
        ], callback=record, options={'maxiter': iterations, 'ftol': 1e-8})
    metrics, volume, _, _ = evaluate(result.x)
    if density_output is not None:
        density_output.parent.mkdir(parents=True, exist_ok=True)
        design = mapping @ result.x
        np.savetxt(density_output, np.column_stack((centers, design, h @ design)),
                   delimiter=',', header=','.join(
                       ['x', 'y'] + (['z'] if nz else []) + ['design', 'density']),
                   comments='', fmt='%.17g')
    return {
        'dimension': model.dim, 'subdivisions': n, 'depth_subdivisions': nz,
        'filter_radius': radius, 'ks_parameter': 2., 'stress_limit': stress_limit,
        'extruded_design': bool(nz and extruded_design), 'design_variables': count,
        'volume_limit': .4, 'initial': initial, 'final': metrics, 'volume': volume,
        'normalized_stress_residual': metrics['ks'] / stress_limit - 1,
        'success': bool(result.success), 'status': int(result.status),
        'message': str(result.message), 'iterations': int(result.nit),
        'history': trace,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--n', type=int, default=20)
    parser.add_argument('--nz', type=int, default=0)
    parser.add_argument('--iterations', type=int, default=80)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--density-output', type=Path)
    parser.add_argument('--extruded-design', action='store_true',
                        help='share design variables across depth layers')
    args = parser.parse_args()
    result = optimize(args.n, args.nz, args.iterations, args.density_output,
                      args.extruded_design)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({key: value for key, value in result.items() if key != 'history'},
                     indent=2))


if __name__ == '__main__':
    main()

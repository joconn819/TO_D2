#!/usr/bin/env python3
"""Bound a fixed two-cell 1D Nitsche/ghost-penalty patch over all cut fractions."""

import json

import numpy as np
from numpy.polynomial import Polynomial as P


def matrix(h, fraction, beta=10., ghost=.5):
    """Two Q1 cells, u(0)=0, symmetric Nitsche at (1+fraction)*h."""
    e = fraction
    normal = np.array([1., -1.])
    trace = np.array([1.-e, e])
    jump = np.array([-2., 1.])
    volume = np.array([[1.+e, -e], [-e, e]])
    return (volume + np.outer(normal, trace) + np.outer(trace, normal) +
            beta*np.outer(trace, trace) + ghost*np.outer(jump, jump)) / h


def main():
    # Polynomial coefficients for h*K with beta=10 and ghost=0.5.
    a, b, c = P([15., -21., 10.]), P([-2., 11., -10.]), P([.5, -1., 10.])
    determinant = a*c-b*b
    trace = a+c
    assert np.allclose(determinant.coef, [3.5, 18.5, 15.])
    assert np.allclose(trace.coef, [15.5, -22., 20.])
    # det >= 3.5 on [0,1]. The convex trace reaches its maximum at an endpoint.
    trace_max = max(trace(0), trace(1))
    determinant_min = determinant(0)
    lower = determinant_min/trace_max
    condition_bound = trace_max**2/determinant_min
    maximum_observed = 0.
    for e in np.linspace(0., 1., 1001):
        for h in (1., .1, .01):
            k = matrix(h, e)
            assert np.allclose(h*k, [[a(e), b(e)], [b(e), c(e)]])
            eigenvalues = np.linalg.eigvalsh(k)*h
            assert eigenvalues[0] >= lower-1e-12
            assert eigenvalues[-1]/eigenvalues[0] <= condition_bound+1e-10
            maximum_observed = max(maximum_observed, eigenvalues[-1]/eigenvalues[0])
    no_ghost = np.linalg.eigvalsh(matrix(1., 0., ghost=0.))
    assert no_ghost[0] < 0
    print(json.dumps(dict(beta=10., ghost=.5, determinant_coefficients=determinant.coef.tolist(),
                          trace_coefficients=trace.coef.tolist(),
                          scaled_eigenvalue_lower_bound=lower,
                          condition_upper_bound=condition_bound,
                          maximum_sampled_condition=maximum_observed,
                          zero_cut_no_ghost_min_eigenvalue=float(no_ghost[0])), indent=2))


if __name__ == "__main__":
    main()

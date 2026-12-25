#!/usr/bin/env python3
"""Independent center-stress and adjoint reference for the Rutsch setup."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

from l_bracket_stress_reference import LBracket, element_operators, von_mises


def run(n):
    model = LBracket(n)
    _, _, bq, constitutive, unit = element_operators((1/n, 1/n), .3)
    center = bq.mean(axis=0)
    young, epsilon, penalty = 100000., .2, 3.
    count = len(model.dofs)
    index = np.arange(count)
    rho = .45 + .08*np.sin(index*.73)
    direction = np.cos(index*.37)
    # A scalar weighted sum exercises the transpose action of all local constraints.
    weights = (1.+.2*np.sin(index*.31))/count

    def evaluate(density, derivative=False):
        modulus = young*density**penalty
        matrix = coo_matrix(((modulus[:, None, None]*unit).ravel(),
                             (model.rows, model.cols)), shape=(model.size, model.size)).tocsc()
        factor = splu(matrix[model.free][:, model.free])
        u = np.zeros(model.size)
        u[model.free] = factor.solve(model.force[model.free])
        base_stress = np.einsum("ab,bi,ci->ca", young*constitutive, center, u[model.dofs])
        vm, vm_gradient = von_mises(base_stress)
        denominator = epsilon+(1-epsilon)*density
        relaxation = density/denominator
        stress = relaxation*vm
        value = float(weights @ stress)
        if not derivative:
            return value
        local_rhs = np.einsum("c,ca,ab,bi->ci", weights*relaxation, vm_gradient,
                              young*constitutive, center)
        rhs = np.zeros(model.size)
        np.add.at(rhs, model.dofs.ravel(), local_rhs.ravel())
        adjoint = np.zeros(model.size)
        adjoint[model.free] = factor.solve(rhs[model.free], trans="T")
        contraction = np.einsum("ci,ij,cj->c", adjoint[model.dofs], unit, u[model.dofs])
        gradient = weights*epsilon/denominator**2*vm - young*penalty*density**(penalty-1)*contraction
        residual = np.linalg.norm((matrix @ u-model.force)[model.free])/np.linalg.norm(model.force[model.free])
        return value, gradient, float(residual), float(stress.max())

    value, gradient, residual, maximum = evaluate(rho, True)
    step = 1e-4
    fd = (evaluate(rho+step*direction)-evaluate(rho-step*direction))/(2*step)
    adjoint = float(gradient @ direction)
    error = abs(fd-adjoint)/max(abs(fd), abs(adjoint), 1e-12)
    if error > 2e-5 or residual > 1e-8:
        raise ValueError(f"stress derivative or state check failed: {error}, {residual}")
    return dict(grid=[n,n], active_cells=count, stress_sampling="element_center",
                stress_epsilon=epsilon, difference_step=step, weighted_stress=value, maximum_relaxed_stress=maximum,
                relative_state_residual=residual, directional_finite_difference=fd,
                directional_adjoint=adjoint, directional_relative_error=error)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", type=int, choices=(20, 40, 80, 160), default=20)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.grid), indent=2, allow_nan=False)+"\n")

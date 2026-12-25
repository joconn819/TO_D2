#!/usr/bin/env python3
"""Check a two-state local augmented-Lagrangian derivative on the bracket."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

from l_bracket_stress_reference import LBracket, element_operators, von_mises


def run(n, nz=0):
    model = LBracket(n, nz)
    dim = model.dim
    spacing = (1/n, 1/n, .2/nz) if nz else (1/n, 1/n)
    _, _, bq, constitutive, unit = element_operators(spacing, .3)
    center = bq.mean(axis=0)
    count = len(model.dofs)
    index = np.arange(count)
    rho = .45+.08*np.sin(index*.73)
    direction = np.cos(index*.37)
    young, epsilon, penalty = 1e5, .2, 3.
    stress_limit, displacement_limit = 70., 1e-4
    # Independent horizontal load on the same edge for the displacement case.
    force_x = np.zeros_like(model.force)
    force_x[0::dim] = model.force[1::dim]
    loaded_x = np.flatnonzero(force_x)
    stress_r = .01/count
    displacement_r = .01/len(loaded_x)
    stress_lambda = stress_r*(.3+.1*np.sin(index*.19))
    displacement_lambda = displacement_r*(.25+.1*np.cos(np.arange(len(loaded_x))))

    def evaluate(density, derivative=False):
        modulus = young*density**penalty
        matrix = coo_matrix(((modulus[:, None, None]*unit).ravel(), (model.rows, model.cols)),
                            shape=(model.size, model.size)).tocsc()
        factor = splu(matrix[model.free][:, model.free])
        states = []
        for force in (model.force, force_x):
            u = np.zeros(model.size)
            u[model.free] = factor.solve(force[model.free])
            states.append(u)
        us, ud = states
        base = np.einsum("ab,bi,ci->ca", young*constitutive, center, us[model.dofs])
        vm, dvm = von_mises(base)
        den = epsilon+(1-epsilon)*density
        relax = density/den
        gs = relax*vm/stress_limit-1
        gd = -ud[loaded_x]/displacement_limit-1
        hs = np.maximum(0., stress_lambda+stress_r*gs)
        hd = np.maximum(0., displacement_lambda+displacement_r*gd)
        value = (density.mean() + np.sum(hs**2-stress_lambda**2)/(2*stress_r) +
                 np.sum(hd**2-displacement_lambda**2)/(2*displacement_r))
        if not derivative:
            return float(value)
        local_rhs = np.einsum("c,ca,ab,bi->ci", hs*relax/stress_limit, dvm,
                              young*constitutive, center)
        rhs_s = np.zeros(model.size)
        np.add.at(rhs_s, model.dofs.ravel(), local_rhs.ravel())
        rhs_d = np.zeros(model.size)
        rhs_d[loaded_x] = -hd/displacement_limit
        gradient = np.full(count, 1./count) + hs*epsilon/den**2*vm/stress_limit
        for u, rhs in ((us, rhs_s), (ud, rhs_d)):
            adjoint = np.zeros(model.size)
            adjoint[model.free] = factor.solve(rhs[model.free], trans="T")
            gradient -= young*penalty*density**(penalty-1)*np.einsum(
                "ci,ij,cj->c", adjoint[model.dofs], unit, u[model.dofs])
        residual = max(np.linalg.norm((matrix @ u-f)[model.free])/np.linalg.norm(f[model.free])
                       for u, f in zip(states, (model.force, force_x)))
        return float(value), gradient, float(residual), float(gs.max()), float(gd.max())

    value, gradient, residual, gs, gd = evaluate(rho, True)
    step = 1e-4
    fd = (evaluate(rho+step*direction)-evaluate(rho-step*direction))/(2*step)
    adjoint = float(gradient @ direction)
    error = abs(fd-adjoint)/max(abs(fd), abs(adjoint), 1e-12)
    if error > 2e-5 or residual > 1e-8:
        raise ValueError(f"AL derivative or state check failed: {error}, {residual}")
    return dict(grid=[n,n]+([nz] if nz else []), active_cells=count, independent_states=2,
                stress_case="vertical", displacement_case="horizontal",
                al_value=value, maximum_stress_residual=gs, maximum_displacement_residual=gd,
                relative_state_residual=residual, difference_step=step,
                directional_finite_difference=fd, directional_adjoint=adjoint,
                directional_relative_error=error)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", type=int, choices=(20, 40, 80, 160), default=20)
    parser.add_argument("--depth", type=int, choices=(0, 2, 4), default=0)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.grid, args.depth), indent=2, allow_nan=False)+"\n")

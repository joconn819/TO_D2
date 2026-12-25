#!/usr/bin/env python3
"""Check the source-defined L-bracket elastic setup at a coarse fixed field."""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

from l_bracket_stress_reference import LBracket, element_operators

ROOT = Path(__file__).resolve().parents[1]


def run(executable, n):
    young, nu, resultant = 100000., .3, -1.
    model = LBracket(n)
    _, _, _, _, unit = element_operators((1/n, 1/n), nu)
    if len(model.dofs) != 16*n*n//25 or abs(model.force.sum()-resultant) > 1e-12:
        raise ValueError("active domain or load mismatch")
    matrix = coo_matrix(((young*unit[None, :, :]*np.ones((len(model.dofs), 1, 1))).ravel(),
                         (model.rows, model.cols)), shape=(model.size, model.size)).tocsr()
    displacement = np.zeros(model.size)
    displacement[model.free] = spsolve(matrix[model.free][:, model.free], model.force[model.free])
    residual = matrix @ displacement-model.force
    relative_residual = np.linalg.norm(residual[model.free])/np.linalg.norm(model.force[model.free])
    reaction = residual[model.fixed].reshape(-1, 2).sum(axis=0)
    compliance = float(model.force @ displacement)
    command = [str(executable), "--gmsh-elasticity-reference",
               str(ROOT/f"cases/meshes/l-bracket-{n}x{n}.msh"),
               "--clamp-boundary-physical-id", "1", "--load-boundary-physical-id", "2",
               "--vertical-traction", "-20", "--young-modulus", str(young),
               "--poisson-ratio", str(nu), "--kinematics", "plane_stress"]
    native = json.loads(subprocess.check_output(command, text=True, timeout=60))
    gap = abs(native["compliance"]/compliance-1)
    if (gap > 1e-8 or relative_residual > 1e-8 or abs(reaction[1]+resultant) > 1e-8 or
            abs(native["applied_vertical_force"]-resultant) > 1e-10):
        raise ValueError("source setup verification failed")
    return dict(grid=[n,n], active_cells=len(model.dofs), active_area=len(model.dofs)/n**2,
                young_modulus=young, poisson_ratio=nu, plane_stress=True,
                load_segment=[.95,1.], load_height=.4, vertical_resultant=resultant,
                independent_compliance=compliance, independent_residual=float(relative_residual),
                support_reaction_xy=reaction.tolist(), relative_native_gap=gap, native=native)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--grid", type=int, choices=(20, 40, 80, 160), default=20)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.executable.resolve(), args.grid), indent=2, allow_nan=False)+"\n")

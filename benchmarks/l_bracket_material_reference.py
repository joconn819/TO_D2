#!/usr/bin/env python3
"""Independent regional plane-stress Q1 checks for the 20x20 imported bracket."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.special import logsumexp
from scipy.spatial import cKDTree

from l_bracket_stress_reference import LBracket, element_operators, von_mises

ROOT = Path(__file__).resolve().parents[1]


def evaluate(design, model, radius=.075, parameter=2.):
    centers = (model.origins + .5) / 20
    distances = cKDTree(centers).sparse_distance_matrix(
        cKDTree(centers), radius, output_type="coo_matrix")
    weights = coo_matrix((radius - distances.data, (distances.row, distances.col)),
                         shape=distances.shape).tocsr()
    weights = weights.multiply(1 / np.asarray(weights.sum(axis=1))).tocsr()
    rho = weights @ design
    young = np.where(centers[:, 1] < .4, 1.5, .8)
    nu = np.where(centers[:, 1] < .4, .30, .20)
    operators = {v: element_operators((.05, .05), v) for v in (.30, .20)}
    d = np.array([operators[v][3] for v in nu]) * young[:, None, None]
    ke = np.array([operators[v][4] for v in nu]) * young[:, None, None]
    factor = .001 + .999 * rho**3
    derivative = 3 * .999 * rho**2
    matrix = coo_matrix(((factor[:, None, None] * ke).ravel(),
                         (model.rows, model.cols)), shape=(model.size, model.size)).tocsc()
    solver = splu(matrix[model.free][:, model.free])
    u = np.zeros(model.size)
    u[model.free] = solver.solve(model.force[model.free])
    strain = np.einsum("qai,ci->cqa", model.b, u[model.dofs])
    unit_stress = np.einsum("cab,cqb->cqa", d, strain)
    vm, vm_gradient = von_mises(factor[:, None, None] * unit_stress)
    logs = parameter * vm[model.sample]
    normalizer = logsumexp(logs)
    ks = (normalizer - np.log(logs.size)) / parameter
    w = np.zeros_like(vm)
    w[model.sample] = np.exp(logs - normalizer)
    direct = np.einsum("cq,cqa,cqa->c", w, vm_gradient, unit_stress)
    local_rhs = np.einsum("cq,cqa,cab,qbi,c->ci", w, vm_gradient, d, model.b, factor)
    rhs = np.zeros(model.size)
    np.add.at(rhs, model.dofs.ravel(), local_rhs.ravel())
    adjoint = np.zeros(model.size)
    adjoint[model.free] = solver.solve(rhs[model.free], trans="T")
    contraction = np.einsum("ci,cij,cj->c", adjoint[model.dofs], ke, u[model.dofs])
    stress_gradient = weights.T @ (derivative * (direct - contraction))
    compliance_gradient = weights.T @ (-derivative * np.einsum(
        "ci,cij,cj->c", u[model.dofs], ke, u[model.dofs]))
    return (float(model.force @ u), float(ks), compliance_gradient, stress_gradient)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True)
    parser.add_argument("--backend", choices=("serial", "cuda"), default="serial")
    parser.add_argument("--portable", action="store_true")
    args = parser.parse_args()
    command = [args.executable, "--gmsh-elasticity-optimize",
               str(ROOT / "cases/meshes/l-bracket-20x20-materials.msh"),
               "--clamp-boundary-physical-id", "1", "--load-boundary-physical-id", "2",
               "--young-modulus", "1", "--poisson-ratio", ".25",
               "--vertical-resultant", "-1", "--kinematics", "plane_stress",
               "--volume-fraction", ".4", "--filter-radius", ".075",
               "--minimum-stiffness-ratio", ".001", "--iterations", "0",
               "--backend", args.backend, "--export-initial-gradients", "true",
               "--ks-stress-upper-bound", "32.71891177986164",
               "--ks-stress-scale", "27.26575981655137",
               "--ks-stress-parameter", "2",
               "--ks-stress-aggregation", "volume_normalized_log_mean_exp",
               "--gmsh-elastic-materials-json", json.dumps([
                   dict(physical_id=4, young_modulus=1.5, poisson_ratio=.30),
                   dict(physical_id=5, young_modulus=.8, poisson_ratio=.20)])]
    if args.portable:
        command.extend(["--operator-representation", "matrix_free_portable",
                        "--linear-solver", "CGJacobi", "--solver-tolerance", "1e-11"])
    native = json.loads(subprocess.check_output(command, text=True))
    model = LBracket(20)
    centers = np.asarray(native["final_cell_centers_active_cell_order"])
    indices = {tuple(origin): i for i, origin in enumerate(model.origins)}
    order = np.array([indices[tuple(np.floor(c * 20).astype(int))] for c in centers])
    design = np.full(len(model.dofs), .4)
    compliance, ks, dc, ds = evaluate(design, model)
    def gap(a, b):
        return float(np.linalg.norm(np.asarray(a)-b) / max(np.linalg.norm(b), 1e-12))
    gaps = dict(compliance=gap(native["initial_compliance"], compliance),
                ks=gap(native["initial_ks_von_mises_stress"], ks),
                compliance_gradient=gap(native["initial_design_objective_gradient"], dc[order]),
                stress_gradient=gap(native["initial_design_stress_gradient"], ds[order]))
    direction = np.sin(np.arange(len(design)) * .73)
    step = 1e-6
    plus, minus = evaluate(design+step*direction, model), evaluate(design-step*direction, model)
    gaps["stress_directional_fd"] = gap((plus[1]-minus[1])/(2*step), ds @ direction)
    gaps["compliance_directional_fd"] = gap((plus[0]-minus[0])/(2*step), dc @ direction)
    print(json.dumps(gaps, indent=2))
    if max(gaps.values()) > 2e-5:
        sys.exit("regional reference mismatch")


if __name__ == "__main__":
    main()

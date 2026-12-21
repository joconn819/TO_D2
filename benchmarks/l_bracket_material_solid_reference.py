#!/usr/bin/env python3
"""Independent sharp Q1 reanalysis of the regional 40x40 bracket solid."""
import argparse
import csv
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

from l_bracket_stress_reference import LBracket, element_operators, von_mises


def read_rows(directory, suffix):
    paths = list(directory.glob("*." + suffix))
    if len(paths) != 1:
        raise ValueError(f"expected one {suffix} file")
    with paths[0].open(newline="") as stream:
        return list(csv.DictReader(stream))


def check(directory, executable=None):
    model = LBracket(40)
    model.force *= 200000.
    centers = read_rows(directory, "cell-centers.csv")
    mask = read_rows(directory, "solid-mask.csv")
    if len(centers) != len(mask) or len(mask) != len(model.dofs):
        raise ValueError("mask and center counts must match the mesh")
    native = json.loads(next(directory.glob("*.solid-reanalysis.json")).read_text())
    indices = {tuple(origin): i for i, origin in enumerate(model.origins)}
    order = [indices[tuple(np.floor(np.array([float(c["x_center"]),
                                              float(c["y_center"])]) * 40).astype(int))]
             for c in centers]
    retained = np.zeros(len(model.dofs), dtype=bool)
    for c, m, index in zip(centers, mask, order):
        if c["active_cell_index"] != m["active_cell_index"]:
            raise ValueError("mask order mismatch")
        retained[index] = bool(int(m["retained"]))
    centers_xy = (model.origins + .5) / 40
    young = np.where(centers_xy[:, 1] < .4, 77e9, 63e9)
    nu = np.where(centers_xy[:, 1] < .4, .26, .24)
    operators = {v: element_operators((.025, .025), v) for v in (.26, .24)}
    d = np.array([operators[v][3] for v in nu]) * young[:, None, None]
    ke = np.array([operators[v][4] for v in nu]) * young[:, None, None]
    values = (retained[:, None, None] * ke).ravel()
    matrix = coo_matrix((values, (model.rows, model.cols)),
                        shape=(model.size, model.size)).tocsc()
    used = np.unique(model.dofs[retained])
    free = np.setdiff1d(used, model.fixed)
    if np.any(np.abs(model.force[np.setdiff1d(np.arange(model.size), used)]) > 0):
        raise ValueError("retained solid omits loaded nodes")
    u = np.zeros(model.size)
    u[free] = splu(matrix[free][:, free]).solve(model.force[free])
    strain = np.einsum("qai,ci->cqa", model.b, u[model.dofs[retained]])
    stress = np.einsum("cab,cqb->cqa", d[retained], strain)
    vm, _ = von_mises(stress)
    compliance = float(model.force @ u)
    peak = float(vm.max())
    residual = float(np.linalg.norm((matrix @ u - model.force)[free]) /
                     np.linalg.norm(model.force[free]))
    uniform_ke = 70e9 * element_operators((.025, .025), .25)[4]
    uniform_matrix = coo_matrix(
        ((retained[:, None, None] * uniform_ke).ravel(), (model.rows, model.cols)),
        shape=(model.size, model.size)).tocsc()
    uniform_u = np.zeros(model.size)
    uniform_u[free] = splu(uniform_matrix[free][:, free]).solve(model.force[free])
    uniform_compliance = float(model.force @ uniform_u)
    gaps = dict(compliance=abs(compliance-native["compliance"]) / abs(compliance),
                sampled_stress=abs(peak-native["maximum_sampled_von_mises_stress"]) / peak,
                free_residual=residual, retained_cells=int(retained.sum()),
                uniform_compliance=uniform_compliance,
                regional_compliance_change=(compliance-uniform_compliance) / uniform_compliance)
    if executable:
        mask_path = next(directory.glob("*.solid-mask.csv"))
        control = json.loads(subprocess.check_output([
            executable, "--gmsh-elasticity-solid-reanalysis",
            str(Path(__file__).resolve().parents[1] / "cases/meshes/l-bracket-40x40-materials.msh"),
            "--retained-cell-mask-csv", str(mask_path),
            "--clamp-boundary-physical-id", "1", "--load-boundary-physical-id", "2",
            "--young-modulus", "70000000000", "--poisson-ratio", ".25",
            "--vertical-resultant", "-200000", "--kinematics", "plane_stress"], text=True))
        gaps["uniform_control"] = abs(control["compliance"]-uniform_compliance) / uniform_compliance
        if gaps["uniform_control"] > 1e-7:
            raise ValueError(f"uniform control failed: {gaps}")
    if max(gaps[k] for k in ("compliance", "sampled_stress", "free_residual")) > 1e-7:
        raise ValueError(f"independent solid check failed: {gaps}")
    return gaps


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--executable")
    args = parser.parse_args()
    print(json.dumps(check(args.directory, args.executable), indent=2))

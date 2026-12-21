#!/usr/bin/env python3
"""Refine one fixed regional 2D bracket solid without changing its geometry."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

from l_bracket_stress_reference import (LBracket, element_operators,
                                       principal_stresses, von_mises)
from l_bracket_material_solid_reference import read_rows


def evaluate(directory, refinement):
    if refinement not in (1, 2, 3):
        raise ValueError("refinement must be 1, 2 or 3")
    centers = read_rows(directory, "cell-centers.csv")
    masks = read_rows(directory, "solid-mask.csv")
    if len(centers) != 1024 or len(masks) != len(centers):
        raise ValueError("expected the 40x40 bracket mask")
    base = {}
    for center, mask in zip(centers, masks):
        if center["active_cell_index"] != mask["active_cell_index"]:
            raise ValueError("mask order mismatch")
        cell = tuple(np.floor(40 * np.array([float(center["x_center"]),
                                            float(center["y_center"])])).astype(int))
        base[cell] = bool(int(mask["retained"]))
    n = 40 * refinement
    model = LBracket(n)
    model.force *= 200000.
    retained = np.array([base[tuple(origin // refinement)] for origin in model.origins])
    xy = (model.origins + .5) / n
    young = np.where(xy[:, 1] < .4, 77e9, 63e9)
    nu = np.where(xy[:, 1] < .4, .26, .24)
    operators = {v: element_operators((1/n, 1/n), v) for v in (.26, .24)}
    d = np.array([operators[v][3] for v in nu]) * young[:, None, None]
    ke = np.array([operators[v][4] for v in nu]) * young[:, None, None]
    matrix = coo_matrix(((retained[:, None, None] * ke).ravel(),
                         (model.rows, model.cols)), shape=(model.size, model.size)).tocsc()
    used = np.unique(model.dofs[retained])
    free = np.setdiff1d(used, model.fixed)
    if np.any(model.force[np.setdiff1d(np.arange(model.size), used)]):
        raise ValueError("mask omits loaded nodes")
    u = np.zeros(model.size)
    u[free] = splu(matrix[free][:, free]).solve(model.force[free])
    residual = float(np.linalg.norm((matrix @ u-model.force)[free]) /
                     np.linalg.norm(model.force[free]))
    strain = np.einsum("qai,ci->cqa", model.b, u[model.dofs[retained]])
    stress = np.einsum("cab,cqb->cqa", d[retained], strain)
    vm, _ = von_mises(stress)
    principal = principal_stresses(stress)
    quadrature = operators[.26][1]
    points = (model.origins[retained, None, :] + quadrature[None, :, :]) / n
    c, q = np.unravel_index(np.argmax(vm), vm.shape)
    x, y = points[..., 0], points[..., 1]
    region = ((y < .9) & (np.hypot(x-.4, y-.4) >= .1) &
              (np.hypot(x-.975, y-.4) >= .1))
    if residual > 1e-8 or not np.isfinite(residual) or not np.any(region):
        raise ValueError("solid equilibrium or sampling gate failed")
    return dict(refinement=refinement, grid=[n, n], solid_cells=int(retained.sum()),
                area=float(retained.sum()/n**2), compliance=float(model.force @ u),
                sampled_peak=float(vm.max()), peak_xy=points[c, q].tolist(),
                optimization_region_peak=float(vm[region].max()),
                region_quadrature_area=float(region.sum() / (4 * n**2)),
                region_mean_von_mises=float(vm[region].mean()),
                region_rms_von_mises=float(np.sqrt(np.mean(vm[region]**2))),
                region_maximum_principal_stress=float(principal[..., 2][region].max()),
                region_minimum_principal_stress=float(principal[..., 0][region].min()),
                maximum_principal_stress=float(principal[..., 2].max()),
                minimum_principal_stress=float(principal[..., 0].min()),
                free_residual=residual, continuous_peak_bound=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--refinement", type=int, choices=(1, 2, 3), required=True)
    args = parser.parse_args()
    print(json.dumps(evaluate(args.directory, args.refinement), indent=2))

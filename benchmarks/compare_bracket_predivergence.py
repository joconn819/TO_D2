#!/usr/bin/env python3
"""Measure independent response sensitivity between two bracket fields."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.special import softmax

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from compare_l_bracket_stress_3d import read_density
from l_bracket_stress_reference import LBracket


def sample_weights(model, density):
    """Recover the independent maximum-principal KS sample weights."""
    modulus = .001 + .999*density**3
    matrix = coo_matrix(((modulus[:, None, None]*model.ke[None, :, :]).ravel(),
                         (model.rows, model.cols)), shape=(model.size, model.size)).tocsc()
    u = np.zeros(model.size)
    u[model.free] = splu(matrix[model.free][:, model.free]).solve(model.force[model.free])
    strain = np.einsum("qai,ci->cqa", model.b, u[model.dofs])
    stress = np.einsum("ab,cqb->cqa", model.d, strain)*modulus[:, None, None]
    xx, yy, zz, xy, yz, xz = np.moveaxis(stress, -1, 0)
    tensor = np.stack((xx,xy,xz,xy,yy,yz,xz,yz,zz), axis=-1).reshape(stress.shape[:-1]+(3,3))
    eigenvalues = np.linalg.eigvalsh(tensor)[model.sample]
    return softmax(2*eigenvalues[:, 2]), eigenvalues


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("serial_field", type=Path)
    parser.add_argument("cuda_field", type=Path)
    args = parser.parse_args()
    model = LBracket(20, 2)
    fields = [read_density(path, 20, 2) for path in (args.serial_field, args.cuda_field)]
    density = [np.array([field[tuple(origin)] for origin in model.origins]) for field in fields]
    (a, ga, ca), (b, gb, cb) = [model.evaluate(d, 2., "maximum_principal") for d in density]
    (wa, ea), (wb, eb) = [sample_weights(model, d) for d in density]
    def gap(x, y):
        return float(np.linalg.norm(x-y)/np.linalg.norm(x))
    print(json.dumps({"maximum_density_difference": float(abs(density[0]-density[1]).max()),
                      "relative_density_norm_difference": gap(*density),
                      "ks": [a["ks"], b["ks"]], "compliance": [a["compliance"], b["compliance"]],
                      "relative_stress_gradient_difference": gap(ga, gb),
                      "relative_compliance_gradient_difference": gap(ca, cb),
                      "ks_weight_total_variation": float(abs(wa-wb).sum()/2),
                      "minimum_top_eigenvalue_gap_at_top_samples": float(min(
                          (e[:, 2]-e[:, 1])[np.argsort(-wa)[:5]].min() for e in (ea, eb)))},
                     indent=2))


if __name__ == "__main__":
    main()

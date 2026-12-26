"""Independently reassemble the 3D scoped bracket and compare backend fields."""
import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

from l_bracket_stress_reference import LBracket, element_operators


def audit(prefix, case):
    summary = json.loads(Path(str(prefix)+".optimization.json").read_text())
    with Path(str(prefix)+".density.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    model = LBracket(20, 2)
    rho = np.array([float(r["density"]) for r in rows])
    centers = np.array([[float(r[k]) for k in "xyz"] for r in rows])
    spacing = np.array([.05, .05, .1])
    assert np.max(abs(centers-(model.origins+.5)*spacing)) < 1e-12
    patch_force = -model.force[1::3].copy()
    primary = next(c["resultant"] for c in case["load"]["cases"]
                   if c["name"] == case["load"]["objective_case"])
    for d in range(3):
        model.force[d::3] = primary[d]*patch_force
    reference, _, _ = model.evaluate(rho)
    _, _, _, _, ke = element_operators(spacing, .25)
    stiffness = .001+.999*rho**3
    matrix = coo_matrix(((stiffness[:, None, None]*ke).ravel(), (model.rows, model.cols)),
                        shape=(model.size,)*2).tocsc()
    factor = splu(matrix[model.free][:, model.free])
    secondary = next(c["resultant"] for c in case["load"]["cases"]
                     if c["name"] != case["load"]["objective_case"])
    force = np.zeros(model.size)
    for d in range(3):
        force[d::3] = secondary[d]*patch_force
    state = np.zeros(model.size)
    state[model.free] = factor.solve(force[model.free])
    corners, _, _, _, _ = element_operators(spacing, .25)
    point = case["constraints"][1]["point"]
    coordinates = np.array([point[k] for k in "xyz"])/spacing
    assert np.max(abs(coordinates-np.rint(coordinates))) < 1e-10, "audit requires a mesh node"
    candidates = np.argwhere(np.all(model.origins[:, None, :]+corners[None, :, :] ==
                                    np.rint(coordinates).astype(int), axis=2))
    cell, corner = candidates[0]
    dofs = model.dofs.reshape(len(rho), 8, 3)[cell, corner]
    displacement = np.linalg.norm(state[dofs])
    residual = np.linalg.norm((matrix@state-force)[model.free])/np.linalg.norm(force[model.free])
    ks = reference["ks"]
    if summary["stress_aggregation"] == "conservative_maximum":
        ks += math.log(reference["sample_count"])/2.  # Case uses ks_parameter=2.
    values = {"final_compliance": reference["compliance"],
              "final_ks_von_mises_stress": ks, "final_displacement": displacement}
    errors = {k: float(abs(v-summary[k])/max(1., abs(summary[k]))) for k, v in values.items()}
    assert max(errors.values()) < 2e-7, errors
    assert residual < 1e-9
    return {"relative_errors": errors, "secondary_free_residual": float(residual)}, rho


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prefixes", nargs="+", type=Path)
    parser.add_argument("--case", type=Path, default=Path(__file__).resolve().parents[1] /
                        "cases/l-bracket-scoped-stress-displacement-3d.json")
    args = parser.parse_args()
    case = json.loads(args.case.read_text())
    results = [audit(prefix, case) for prefix in args.prefixes]
    report = {"audits": [r[0] for r in results]}
    if len(results) == 2:
        gap = float(np.max(abs(results[0][1]-results[1][1])))
        assert gap < 1e-6, gap
        report["maximum_density_difference"] = gap
    print(json.dumps(report, indent=2))

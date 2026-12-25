#!/usr/bin/env python3
"""Independently check separately selected 3D stress and displacement states."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.special import logsumexp
from scipy.spatial import cKDTree

from elasticity_3d_q1_reference import _CORNERS, _element_stiffness, _load_vector, solve
from l_bracket_stress_reference import element_operators, von_mises
from density_grid_3d import read_vtu_density_3d

ROOT = Path(__file__).resolve().parents[1]
CASE = ROOT/"cases/elasticity-scoped-stress-displacement-3d.json"


def stress_response(case, density, spec):
    mesh = case["mesh"]
    nx, ny, nz = (mesh[k] for k in ("nx", "ny", "nz"))
    spacing = tuple(mesh[k]/n for k, n in zip(("width", "height", "depth"), (nx, ny, nz)))
    young, nu = (case["material"][k] for k in ("young_modulus", "poisson_ratio"))
    floor = case["optimization"].get("minimum_stiffness_ratio", .001)
    penalty = case["optimization"].get("penalty", 3.)
    unit = _element_stiffness(*spacing, nu)*young
    k, j, i = np.indices((nz, ny, nx))
    origins = np.stack((i.ravel(), j.ravel(), k.ravel()), axis=1)
    nodes = origins[:, None, :] + _CORNERS[None, :, :]
    node_ids = (nodes[:, :, 2]*(ny+1)+nodes[:, :, 1])*(nx+1)+nodes[:, :, 0]
    dofs = (3*node_ids[:, :, None]+np.arange(3)).reshape(-1, 24)
    rho = np.asarray(density).reshape(-1)
    modulus = floor+(1-floor)*rho**penalty
    rows, cols = np.repeat(dofs, 24, axis=1).ravel(), np.tile(dofs, (1, 24)).ravel()
    size = 3*(nx+1)*(ny+1)*(nz+1)
    matrix = coo_matrix(((modulus[:, None, None]*unit).ravel(), (rows, cols)),
                        shape=(size, size)).tocsr()
    load = next(l for l in case["load"]["cases"] if l["name"] == spec["load_case"])
    rhs, _ = _load_vector(dict(case, load=load), nx, ny, nz, (0., 0., 0.), spacing)
    fixed_nodes = np.arange((ny+1)*(nz+1))*(nx+1)
    fixed = (3*fixed_nodes[:, None]+np.arange(3)).ravel()
    free = np.setdiff1d(np.arange(size), fixed)
    u = np.zeros(size)
    u[free] = spsolve(matrix[free][:, free], rhs[free])
    _, _, bq, constitutive, _ = element_operators(spacing, nu)
    strain = np.einsum("ai,ci->ca", bq.mean(axis=0), u[dofs])
    sigma = np.einsum("ab,cb,c->ca", young*constitutive, strain, modulus)
    vm, _ = von_mises(sigma)
    position = (origins+.5)/np.array([nx, ny, nz])
    region = np.asarray(spec["region"]).reshape(3, 2)
    selected = np.all((position >= region[:, 0]) & (position <= region[:, 1]), axis=1)
    values = vm[selected]
    if not len(values):
        raise ValueError("empty stress region")
    ks = float(logsumexp(spec["ks_parameter"]*values)/spec["ks_parameter"])
    residual = np.linalg.norm((matrix @ u-rhs)[free])/np.linalg.norm(rhs[free])
    return ks, float(residual)


def verify(directory, case_path=CASE):
    case = json.loads(case_path.read_text())
    prefix = directory/case["name"]
    summary = json.loads(prefix.with_suffix(".optimization.json").read_text())
    density = np.asarray(read_vtu_density_3d(prefix.with_suffix(".vtu")).density)
    displacement, stress = case["constraints"]
    specs = {item["type"]: item for item in summary["response_constraints"]}
    if (specs[displacement["type"]]["load_case"] != displacement["load_case"] or
            specs[stress["type"]]["load_case"] != stress["load_case"]):
        raise ValueError("incorrect constraint scopes")
    gaps = []
    initial = np.full_like(density, case["optimization"]["volume_fraction"])
    seed = case["optimization"].get("initial_design_file")
    if seed:
        raw = np.asarray(json.loads((case_path.parent / seed).read_text())["values"])
        mesh = case["mesh"]
        nx, ny, nz = (mesh[k] for k in ("nx", "ny", "nz"))
        k, j, i = np.indices((nz, ny, nx))
        points = np.stack(((i.ravel()+.5)*mesh["width"]/nx,
                           (j.ravel()+.5)*mesh["height"]/ny,
                           (k.ravel()+.5)*mesh["depth"]/nz), axis=1)
        radius = case["optimization"]["filter_radius"]
        tree = cKDTree(points)
        filtered = []
        for point in points:
            neighbors = tree.query_ball_point(point, radius)
            weights = np.maximum(0., radius-np.linalg.norm(points[neighbors]-point, axis=1))
            filtered.append(weights @ raw[neighbors]/weights.sum())
        initial = np.asarray(filtered).reshape(density.shape)
    for phase, field in (("initial", initial),
                         ("final", density)):
        load = next(l for l in case["load"]["cases"] if l["name"] == displacement["load_case"])
        state = solve(dict(case, load=load), field, point=displacement["point"])
        disp = float(np.linalg.norm(state["point_displacement"]))
        ks, residual = stress_response(case, field, stress)
        if max(residual, state["relative_free_residual"]) > 1e-8:
            raise ValueError("independent state residual")
        for spec, expected in ((displacement, disp), (stress, ks)):
            actual = specs[spec["type"]][phase]
            gaps.append(abs(actual-expected)/max(1., abs(expected)))
    if max(gaps) > 2e-6:
        raise ValueError(f"independent response mismatch {gaps}")
    if (any(item["normalized_final_residual"] > 1e-5 for item in specs.values()) or
            summary["volume_fraction"] > case["optimization"]["volume_fraction"] + 1e-4 or
            summary["final_objective"] >= summary["initial_objective"] or
            summary["iterations"] > case["optimization"]["iterations"]):
        raise ValueError("final feasibility, descent or iteration budget failed")
    if seed and any(abs(item["normalized_final_residual"]) > 1e-5 for item in specs.values()):
        raise ValueError("warm-started constraints are not both active")
    return dict(max_relative_gap=float(max(gaps)), constraints=summary["response_constraints"],
                iterations=summary["iterations"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--case", type=Path, default=CASE)
    args = parser.parse_args()
    print(json.dumps(verify(args.directory, args.case), indent=2))

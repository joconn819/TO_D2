#!/usr/bin/env python3
"""Independently reanalyze displacement and KS stress on a combined MMA case."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.special import logsumexp

from multiload_cantilever_reference import read_density_vtu, solve_load_case
from displacement_constraint_reference import _shape, _element_dofs

ROOT = Path(__file__).resolve().parents[1]


def responses(case, density):
    loads = case["load"].get("cases", [])
    if loads:
        values = []
        for load in loads:
            single = dict(case, load={"vertical_traction": load["vertical_traction"],
                                      "patch": load["patch"]})
            values.append(responses(single, density))
        def aggregate(key):
            if key == "compliance":
                name = case["load"].get("objective_case")
                mode = case["load"]["aggregation"]
            else:
                spec = next(c for c in case["constraints"] if c["type"] == key)
                name = spec.get("load_case")
                mode = spec.get("load_aggregation", "weighted_sum")
            if name:
                return next(v[key] for load, v in zip(loads, values) if load["name"] == name)
            if mode == "worst_case":
                return max(v[key] for v in values)
            return float(sum(load["weight"]*v[key] for load, v in zip(loads, values)))
        return {key: aggregate(key) for key in values[0]}
    state = solve_load_case(case, case["load"], density, return_displacement=True)
    u = state["displacement"]
    mesh, mat, opt = case["mesh"], case["material"], case["optimization"]
    nx, ny = mesh["nx"], mesh["ny"]
    hx, hy = mesh["width"] / nx, mesh["height"] / ny
    young, nu = mat["young_modulus"], mat["poisson_ratio"]
    lam, mu = nu / ((1+nu)*(1-2*nu)), 1/(2*(1+nu))
    displacement = next(c for c in case["constraints"] if c["type"] in ("displacement_projection", "displacement_magnitude"))
    x, y = displacement["point"]["x"] * mesh["width"], displacement["point"]["y"] * mesh["height"]
    ix, iy = min(nx-1, int(x/hx)), min(ny-1, int(y/hy))
    shape, _, _ = _shape(2*(x-ix*hx)/hx-1, 2*(y-iy*hy)/hy-1)
    local = u[_element_dofs(ix, iy, nx)].reshape(4, 2)
    if displacement["type"] == "displacement_magnitude":
        projection = float(np.linalg.norm(shape @ local))
    else:
        direction = np.array(displacement["direction"], dtype=float)
        direction /= np.linalg.norm(direction)
        projection = float(direction @ (shape @ local))
    stresses = []
    for j in range(ny):
        for i in range(nx):
            # The independent assembler orders nodes BL, BR, TL, TR.
            n0 = j*(nx+1)+i
            ids = [n0, n0+1, n0+nx+1, n0+nx+2]
            local_u = u[[d for node in ids for d in (2*node, 2*node+1)]].reshape(4, 2)
            floor = opt.get("minimum_stiffness_ratio", 1e-3)
            modulus = young * (floor + (1-floor)*density[j,i]**opt.get("penalty", 3))
            for xi in (-1/np.sqrt(3), 1/np.sqrt(3)):
                for eta in (-1/np.sqrt(3), 1/np.sqrt(3)):
                    _, dxi, deta = _shape(xi, eta)
                    order = [0, 1, 3, 2]
                    dx, dy = dxi[order]*2/hx, deta[order]*2/hy
                    ex, ey = dx @ local_u[:,0], dy @ local_u[:,1]
                    shear = (dy @ local_u[:,0] + dx @ local_u[:,1])/2
                    sx = modulus * (2*mu*ex + lam*(ex+ey))
                    sy = modulus * (2*mu*ey + lam*(ex+ey))
                    sz = modulus * lam*(ex+ey)
                    sxy = modulus * 2*mu*shear
                    stresses.append(np.sqrt(.5*((sx-sy)**2+(sy-sz)**2+(sz-sx)**2)+3*sxy**2))
    parameter = next(c["ks_parameter"] for c in case["constraints"]
                     if c["type"] == "ks_maximum_von_mises_stress")
    return {displacement["type"]: projection,
            "ks_maximum_von_mises_stress": float(logsumexp(parameter*np.array(stresses))/parameter),
            "compliance": state["compliance"]}


def check(case, prefix):
    summary = json.loads(Path(str(prefix)+".optimization.json").read_text())
    density = read_density_vtu(Path(str(prefix)+".vtu"), case)
    independent = responses(case, density)
    initial = responses(case, np.full(density.shape, case["optimization"]["volume_fraction"]))
    constraints = {c["type"]: c for c in summary["response_constraints"]}
    assert len(constraints) == 2
    gaps = {}
    for kind, entry in constraints.items():
        assert abs(entry["normalized_final_residual"]) < 1e-5, (kind, entry)
        for label, reference in (("initial", initial), ("final", independent)):
            gap = abs(entry[label]-reference[kind]) / max(abs(reference[kind]), 1e-12)
            assert gap < 2e-6, (kind, label, gap)
            gaps[kind+"_"+label] = gap
    assert abs(summary["volume_fraction"] - case["optimization"]["volume_fraction"]) < 2e-5
    per_load = {}
    for load in case["load"].get("cases", []):
        single = dict(case, load={"vertical_traction": load["vertical_traction"],
                                  "patch": load["patch"]})
        per_load[load["name"]] = responses(single, density)
    for entry in summary.get("load_case_responses", []):
        if entry["name"] in per_load:
            expected = per_load[entry["name"]]["compliance"]
            assert abs(entry["final_compliance"] - expected) / abs(expected) < 2e-6
    return {"gaps": gaps, "final_responses": independent, "per_load": per_load,
            "normalized_residuals": {kind: c["normalized_final_residual"] for kind,c in constraints.items()},
            "volume_fraction": summary["volume_fraction"], "iterations": summary["iterations"]}


def compare(case, first, second):
    fields = [read_density_vtu(Path(str(p)+".vtu"), case) for p in (first, second)]
    histories = []
    for prefix in (first, second):
        with Path(str(prefix)+".csv").open() as stream:
            histories.append(list(csv.DictReader(stream)))
    assert len(histories[0]) == len(histories[1])
    metrics = {}
    for key in ("compliance", "volume_fraction", "max_design_change",
                "displacement_projection", "displacement_constraint_residual"):
        a, b = (np.array([float(row[key]) for row in h]) for h in histories)
        metrics[key] = float(np.max(np.abs(a-b) / np.maximum(1., np.abs(a))))
    metrics["final_density_max_difference"] = float(np.max(np.abs(fields[0]-fields[1])))
    assert metrics["compliance"] < .01
    assert metrics["final_density_max_difference"] < .025
    return metrics


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prefix", type=Path)
    parser.add_argument("--case", type=Path, default=ROOT / "cases/elasticity-multiple-constraints-2d.json")
    parser.add_argument("--compare", type=Path)
    args = parser.parse_args()
    case = json.loads(args.case.read_text())
    print(json.dumps(compare(case, args.prefix, args.compare) if args.compare else
                     check(case, args.prefix), indent=2))

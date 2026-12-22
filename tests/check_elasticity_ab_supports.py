#!/usr/bin/env python3
"""Check independent A/B supports, adjoints and bounded optimization."""
import copy
import argparse
import json
import math
from pathlib import Path
import csv
import subprocess
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "benchmarks"))
from elasticity_ab_supports import Problem


def independent_responses(case, design, *, filtered=False, stress_samples=None):
    """Use a separate 3D Q1 element restricted to plane strain."""
    sys.path.insert(0, str(ROOT / "benchmarks"))
    from elasticity_3d_q1_reference import _element_stiffness
    from scipy.special import logsumexp
    mesh, mat = case["mesh"], case["material"]
    nx, ny = mesh["nx"], mesh["ny"]
    hx, hy = mesh["width"]/nx, mesh["height"]/ny
    nu = mat["poisson"]
    transform = np.zeros((24, 8))
    for layer in range(2):
        for node in range(4):
            for component in range(2):
                transform[3*(4*layer+node)+component, 2*node+component] = 1
    ke = transform.T @ _element_stiffness(hx, hy, 1., nu) @ transform
    centers = np.array([((i+.5)*hx, (j+.5)*hy) for j in range(ny) for i in range(nx)])
    if filtered:
        rho = np.asarray(design).ravel()
    else:
        physical = []
        for center in centers:
            weights = [max(0., case["filter_radius"]-math.dist(center, other)) for other in centers]
            physical.append(np.dot(weights, design)/sum(weights))
        rho = np.array(physical)
    moduli = mat["young"]*(mat["minimum_ratio"]+(1-mat["minimum_ratio"])*rho**mat["penalty"])
    ndof = 2*(nx+1)*(ny+1)
    K = np.zeros((ndof, ndof))
    indices = []
    corners = ((0, 0), (1, 0), (0, 1), (1, 1))
    for j in range(ny):
        for i in range(nx):
            dofs = [2*((j+y)*(nx+1)+i+x)+c for x, y in corners for c in range(2)]
            indices.append(dofs)
            K[np.ix_(dofs, dofs)] += moduli[j*nx+i]*ke
    solutions = {}
    for item in case["cases"]:
        rhs = np.zeros(ndof)
        fixed = []
        for j in range(ny+1):
            for i in range(nx+1):
                if {"left": i == 0, "right": i == nx, "bottom": j == 0, "top": j == ny}[item["support"]]:
                    fixed.extend([2*(j*(nx+1)+i), 2*(j*(nx+1)+i)+1])
        traction = item["traction"]
        side = traction["side"]
        n = ny if side in ("left", "right") else nx
        length = mesh["height"] if side in ("left", "right") else mesh["width"]
        for t in range(n):
            a, b = max(t/n, traction["range"][0]), min((t+1)/n, traction["range"][1])
            if a >= b:
                continue
            # Two-point integration of the linear edge shape functions.
            for q in (-1/math.sqrt(3), 1/math.sqrt(3)):
                s = (a+b)/2 + q*(b-a)/2
                fraction = s*n-t
                for v, shape in ((t, 1-fraction), (t+1, fraction)):
                    i, j = ((0 if side == "left" else nx, v) if side in ("left", "right")
                            else (v, 0 if side == "bottom" else ny))
                    k = 2*(j*(nx+1)+i)
                    rhs[k:k+2] += np.array(traction["vector"])*shape*(b-a)*length/2
        free = np.setdiff1d(np.arange(ndof), fixed)
        u = np.zeros(ndof)
        u[free] = np.linalg.solve(K[np.ix_(free, free)], rhs[free])
        solutions[item["name"]] = u, float(rhs @ u)
    values = [solutions[case["objective"]["case"]][1]]
    for constraint in case["constraints"]:
        u = solutions[constraint["case"]][0]
        if constraint["response"] == "ks_von_mises":
            lo_x, hi_x, lo_y, hi_y = constraint["region"]
            stresses = []
            for k, (cx, cy) in enumerate(centers):
                if not (lo_x <= cx/mesh["width"] <= hi_x and lo_y <= cy/mesh["height"] <= hi_y):
                    continue
                displacement = u[indices[k]].reshape(4, 2)
                points = (0.,) if constraint.get("sampling", "cell_centers") == "cell_centers" else (
                    -1/math.sqrt(3), 1/math.sqrt(3))
                for xi in points:
                    for eta in points:
                        dx = np.array([eta-1, 1-eta, -1-eta, 1+eta])/(2*hx)
                        dy = np.array([xi-1, -1-xi, 1-xi, 1+xi])/(2*hy)
                        grad = np.zeros((3, 3))
                        grad[:2, 0], grad[:2, 1] = dx @ displacement, dy @ displacement
                        strain = (grad+grad.T)/2
                        mu = moduli[k]/(2*(1+nu))
                        lam = moduli[k]*nu/((1+nu)*(1-2*nu))
                        stress = lam*np.trace(strain)*np.eye(3)+2*mu*strain
                        dev = stress-np.trace(stress)*np.eye(3)/3
                        stresses.append(math.sqrt(1.5*np.sum(dev*dev)))
            if stress_samples is not None:
                stress_samples.extend(stresses)
            values.append(constraint["scale"]/constraint["beta"] * logsumexp(
                np.array(stresses)*constraint["beta"]/constraint["scale"]))
        else:
            px, py = constraint["point"]
            i, j = min(nx-1, int(px/hx)), min(ny-1, int(py/hy))
            xi, eta = px/hx-i, py/hy-j
            shape = [(xi if x else 1-xi)*(eta if y else 1-eta) for x, y in corners]
            values.append(float(np.linalg.norm(np.array(shape) @ u[indices[j*nx+i]].reshape(4, 2))))
    return np.array(values)


def packed(problem, x):
    objective, gradient, constraints, volume, vg = problem.evaluate(x)
    return (np.array([objective] + [v for v, _ in constraints] + [volume]),
            np.array([gradient] + [g for _, g in constraints] + [vg]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solution", type=Path)
    parser.add_argument("--executable", type=Path, help="optional native A-compliance control")
    parser.add_argument("--backend", choices=("serial", "cuda"), default="serial")
    args = parser.parse_args()
    case = json.loads((ROOT / "cases/elasticity-ab-supports-2d.json").read_text())
    problem = Problem(case)
    rng = np.random.default_rng(21)
    worst = 0.
    for _ in range(3):
        x = rng.uniform(.3, .5, len(problem.edofs))
        values, gradients = packed(problem, x)
        direction = rng.normal(size=x.size)
        direction /= np.linalg.norm(direction)
        step = 1e-6
        finite = (packed(problem, x + step*direction)[0] -
                  packed(problem, x - step*direction)[0]) / (2*step)
        analytic = gradients @ direction
        gap = np.max(abs(finite-analytic) / np.maximum(1., abs(finite)))
        worst = max(worst, gap)
        assert gap < 2e-6, (finite, analytic)
    x = rng.uniform(.3, .5, len(problem.edofs))
    values, gradients = packed(problem, x)
    for index, name in enumerate(("A", "B")):
        isolated = copy.deepcopy(case)
        isolated["cases"] = [c for c in isolated["cases"] if c["name"] == name]
        isolated["constraints"] = [c for c in isolated["constraints"] if c["case"] == name]
        isolated["objective"] = {"case": name, "response": "compliance"}
        iv, ig = packed(Problem(isolated), x)
        assert np.allclose(iv[1], values[index+1], rtol=1e-12)
        assert np.allclose(ig[1], gradients[index+1], rtol=1e-11, atol=1e-11)
        if name == "A":
            assert np.allclose(iv[0], values[0], rtol=1e-12)
            assert np.allclose(ig[0], gradients[0], rtol=1e-11, atol=1e-11)
    reordered = copy.deepcopy(case)
    reordered["cases"].reverse()
    reordered["constraints"].reverse()
    rv, rg = packed(Problem(reordered), x)
    assert np.allclose(rv, values[[0, 2, 1, 3]])
    assert np.allclose(rg, gradients[[0, 2, 1, 3]])
    changed = copy.deepcopy(case)
    changed["cases"][1]["support"] = "right"
    cv, cg = packed(Problem(changed), x)
    assert np.allclose(cv[:2], values[:2])
    assert np.allclose(cg[:2], gradients[:2])
    assert not np.isclose(cv[2], values[2])
    final_gap = None
    if args.solution:
        result = json.loads(args.solution.read_text())
        assert result["success"]
        independent = independent_responses(case, result["design"])
        reported = np.array([result["compliance"]] + [c["value"] for c in result["constraints"]])
        final_gap = float(np.max(abs(independent-reported)/np.maximum(1., abs(reported))))
        assert final_gap < 1e-9, (independent, reported)
        assert result["volume_fraction"] <= case["volume_fraction"] + 1e-8
        assert all(c["residual"] <= 1e-7 for c in result["constraints"])
    native_gap = None
    if args.executable:
        native_case = {
            "name": "ab-native-a-control", "physics": "elasticity", "benchmark": "cantilever",
            "dimension": 2, "optimizer": "OC", "linear_solver": "SparseDirectUMFPACK",
            "mesh": dict(case["mesh"], type="generated_rectangle"),
            "material": {"young_modulus": case["material"]["young"],
                         "poisson_ratio": case["material"]["poisson"]},
            "load": {"vertical_traction": -1., "patch": {"center_y": .5, "width_y": .5}},
            "optimization": {"volume_fraction": case["volume_fraction"], "iterations": 1,
                             "filter_radius": case["filter_radius"],
                             "minimum_stiffness_ratio": case["material"]["minimum_ratio"],
                             "penalty": case["material"]["penalty"]}}
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            path = root / "case.json"
            path.write_text(json.dumps(native_case))
            subprocess.run([sys.executable, str(ROOT / "tools/topd2.py"), "run", str(path),
                            "--executable", str(args.executable), "--backend", args.backend,
                            "--output-dir", str(root / "out")],
                           check=True, stdout=subprocess.DEVNULL)
            with (root / "out/ab-native-a-control.csv").open() as stream:
                native = float(next(csv.DictReader(stream))["compliance"])
            pilot = problem.evaluate(np.full(len(problem.edofs), case["volume_fraction"]))[0]
            native_gap = abs(native-pilot)/abs(native)
            assert native_gap < 1e-9, (native, pilot)
    print(json.dumps({"maximum_directional_relative_gap": float(worst),
                      "independent_final_relative_gap": final_gap,
                      "native_a_compliance_relative_gap": native_gap,
                      "isolated_case_checks": "passed",
                      "case_reordering": "passed",
                      "independent_support_change": "passed"}, indent=2))


if __name__ == "__main__":
    main()

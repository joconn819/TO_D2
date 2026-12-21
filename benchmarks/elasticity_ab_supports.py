#!/usr/bin/env python3
"""Bounded 2D Q1 NAND pilot with independent support and response bindings."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import solve
from scipy.optimize import minimize
from scipy.special import logsumexp

CORNERS = np.array([(0, 0), (1, 0), (0, 1), (1, 1)])


class Problem:
    def __init__(self, case):
        self.case = case
        m, mat = case["mesh"], case["material"]
        self.nx, self.ny = nx, ny = m["nx"], m["ny"]
        self.width, self.height = w, h = m["width"], m["height"]
        hx, hy = w / nx, h / ny
        self.ndof = 2 * (nx + 1) * (ny + 1)
        if nx * ny > 128 or min(nx, ny) < 2:
            raise ValueError("pilot requires 2–128 cells")
        if (not w > 0 or not h > 0 or not case["filter_radius"] > 0 or
                not 0 < case["volume_fraction"] <= 1 or not mat["young"] > 0 or
                not -1 < mat["poisson"] < .5 or not 0 < mat["minimum_ratio"] <= 1 or
                not mat["penalty"] > 0):
            raise ValueError("invalid geometry, material, filter or volume")
        nu = mat["poisson"]
        lam, mu = nu / ((1 + nu) * (1 - 2 * nu)), 1 / (2 * (1 + nu))
        self.D = mat["young"] * np.array([[lam + 2*mu, lam, 0],
                    [lam, lam + 2*mu, 0], [lam, lam, 0], [0, 0, mu]])
        self.floor, self.p = mat["minimum_ratio"], mat["penalty"]
        self.B = self.strain(.5, .5, hx, hy)
        self.Ke = np.zeros((8, 8))
        for xi in (.5 - .5/math.sqrt(3), .5 + .5/math.sqrt(3)):
            for eta in (.5 - .5/math.sqrt(3), .5 + .5/math.sqrt(3)):
                b = self.strain(xi, eta, hx, hy)
                self.Ke += b.T @ self.D[[0, 1, 3], :] @ b * hx * hy / 4
        self.edofs = np.array([[2*((j+dy)*(nx+1)+i+dx)+c
                               for dx, dy in CORNERS for c in range(2)]
                              for j in range(ny) for i in range(nx)])
        self.centers = np.array([((i+.5)*hx, (j+.5)*hy)
                                 for j in range(ny) for i in range(nx)])
        distances = np.linalg.norm(self.centers[:, None] - self.centers[None, :], axis=2)
        weights = np.maximum(0, case["filter_radius"] - distances)
        self.filter = weights / weights.sum(axis=1)[:, None]
        self.states = {}
        for item in case["cases"]:
            name, side = item["name"], item["support"]
            if name in self.states or side not in ("left", "right", "bottom", "top"):
                raise ValueError("invalid or duplicate case")
            fixed = []
            for j in range(ny+1):
                for i in range(nx+1):
                    if ((side == "left" and i == 0) or (side == "right" and i == nx) or
                        (side == "bottom" and j == 0) or (side == "top" and j == ny)):
                        fixed.extend((2*(j*(nx+1)+i), 2*(j*(nx+1)+i)+1))
            free = np.setdiff1d(np.arange(self.ndof), fixed)
            traction = item["traction"]
            rhs = np.zeros(self.ndof)
            edge = traction["side"]
            if edge not in ("left", "right", "bottom", "top"):
                raise ValueError("invalid traction side")
            lo, hi = traction["range"]
            if not 0 <= lo < hi <= 1:
                raise ValueError("invalid traction range")
            if np.shape(traction["vector"]) != (2,) or not np.any(traction["vector"]):
                raise ValueError("traction requires a nonzero two-component vector")
            n = ny if edge in ("left", "right") else nx
            length = h if edge in ("left", "right") else w
            for t in range(n):
                a, b = max(lo, t/n), min(hi, (t+1)/n)
                if b <= a:
                    continue
                mid = (a+b)*n/2-t
                for q, weight in ((t, 1-mid), (t+1, mid)):
                    i, j = ((0 if edge == "left" else nx, q) if edge in ("left", "right")
                            else (q, 0 if edge == "bottom" else ny))
                    dof = 2*(j*(nx+1)+i)
                    rhs[dof:dof+2] += np.array(traction["vector"])*(b-a)*length*weight
            self.states[name] = (free, rhs)
        if (case["objective"]["case"] not in self.states or
                case["objective"]["response"] != "compliance"):
            raise ValueError("unknown objective case or unsupported response")
        names = set()
        for c in case["constraints"]:
            if (c["case"] not in self.states or c["name"] in names or
                    c["response"] not in ("ks_von_mises", "displacement_magnitude") or
                    not c["bound"] > 0):
                raise ValueError("invalid constraint binding or bound")
            names.add(c["name"])
            if c["response"] == "ks_von_mises" and not (c["scale"] > 0 and c["beta"] > 0):
                raise ValueError("KS scale and beta must be positive")
            if c["response"] == "ks_von_mises":
                x0, x1, y0, y1 = c["region"]
                if not (0 <= x0 < x1 <= 1 and 0 <= y0 < y1 <= 1):
                    raise ValueError("invalid normalized stress region")
                if not np.any((self.centers[:, 0] >= x0*w) & (self.centers[:, 0] <= x1*w) &
                              (self.centers[:, 1] >= y0*h) & (self.centers[:, 1] <= y1*h)):
                    raise ValueError("empty stress region")
            else:
                px, py = c["point"]
                if not (0 <= px <= w and 0 <= py <= h):
                    raise ValueError("displacement point outside domain")

    @staticmethod
    def strain(xi, eta, hx, hy):
        b = np.zeros((3, 8))
        for n, (x, y) in enumerate(CORNERS):
            gx = (1 if x else -1)*(eta if y else 1-eta)/hx
            gy = (1 if y else -1)*(xi if x else 1-xi)/hy
            b[:, 2*n:2*n+2] = [[gx, 0], [0, gy], [gy, gx]]
        return b

    def evaluate(self, x):
        rho = self.filter @ x
        e = self.floor + (1-self.floor)*rho**self.p
        de = (1-self.floor)*self.p*rho**(self.p-1)
        K = np.zeros((self.ndof, self.ndof))
        for dofs, modulus in zip(self.edofs, e):
            K[np.ix_(dofs, dofs)] += modulus*self.Ke
        states = {}
        for name, (free, rhs) in self.states.items():
            u = np.zeros(self.ndof)
            u[free] = solve(K[np.ix_(free, free)], rhs[free], assume_a="pos")
            states[name] = u

        def adjoint(name, du, direct):
            free, _ = self.states[name]
            lam = np.zeros(self.ndof)
            lam[free] = solve(K[np.ix_(free, free)], du[free], assume_a="pos")
            u = states[name]
            grad = direct - de*np.einsum("ni,ij,nj->n", lam[self.edofs], self.Ke, u[self.edofs])
            return self.filter.T @ grad

        objname = self.case["objective"]["case"]
        u = states[objname]
        obj = float(self.states[objname][1] @ u)
        grad = adjoint(objname, self.states[objname][1], np.zeros_like(rho))
        constraints = []
        for c in self.case["constraints"]:
            name = c["case"]
            u = states[name]
            du, direct = np.zeros(self.ndof), np.zeros_like(rho)
            if c["response"] == "ks_von_mises":
                x0, x1, y0, y1 = c["region"]
                selected = np.flatnonzero((self.centers[:, 0] >= x0*self.width) &
                    (self.centers[:, 0] <= x1*self.width) & (self.centers[:, 1] >= y0*self.height) &
                    (self.centers[:, 1] <= y1*self.height))
                if not len(selected):
                    raise ValueError("empty stress region")
                base = self.D @ self.B
                stresses = np.array([e[i]*(base @ u[self.edofs[i]]) for i in selected])
                xx, yy, zz, xy = stresses.T
                vm = np.sqrt(np.maximum(1e-30, .5*((xx-yy)**2+(yy-zz)**2+(zz-xx)**2)+3*xy**2))
                z = c["beta"]*vm/c["scale"]
                value = float(c["scale"]*logsumexp(z)/c["beta"])
                weights = np.exp(z-logsumexp(z))
                for k, i in enumerate(selected):
                    ds = np.array([(2*xx[k]-yy[k]-zz[k])/2, (2*yy[k]-xx[k]-zz[k])/2,
                                   (2*zz[k]-xx[k]-yy[k])/2, 3*xy[k]])/vm[k]
                    ds *= weights[k]
                    du[self.edofs[i]] += e[i]*(ds @ base)
                    direct[i] += de[i]*(ds @ (base @ u[self.edofs[i]]))
            elif c["response"] == "displacement_magnitude":
                px, py = c["point"]
                if not (0 <= px <= self.width and 0 <= py <= self.height):
                    raise ValueError("displacement point outside domain")
                a = min(self.nx-1, int(px/self.width*self.nx))
                b = min(self.ny-1, int(py/self.height*self.ny))
                xi, eta = px/self.width*self.nx-a, py/self.height*self.ny-b
                weights = np.array([(xi if dx else 1-xi)*(eta if dy else 1-eta) for dx, dy in CORNERS])
                dofs = self.edofs[b*self.nx+a].reshape(4, 2)
                disp = weights @ u[dofs]
                value = float(np.linalg.norm(disp))
                if value > 0:
                    du[dofs] += weights[:, None]*disp[None, :]/value
            else:
                raise ValueError("unsupported response")
            constraints.append((value, adjoint(name, du, direct)))
        return obj, grad, constraints, float(rho.mean()), self.filter.T @ np.full(len(rho), 1/len(rho))


def optimize(case, iterations=200):
    if not 1 <= iterations <= 200:
        raise ValueError("pilot iteration cap must be in [1, 200]")
    problem = Problem(case)
    x0 = np.full(len(problem.edofs), case["volume_fraction"])
    initial = problem.evaluate(x0)
    scale = initial[0]
    last_x, last_result = None, None
    history = []
    def evaluate(x):
        nonlocal last_x, last_result
        if last_x is None or not np.array_equal(x, last_x):
            last_x, last_result = x.copy(), problem.evaluate(x)
        return last_result
    def objective(x):
        f, g, *_ = evaluate(x)
        return f/scale, g/scale
    def bounds(x):
        _, _, cs, vol, _ = evaluate(x)
        return np.array([case["volume_fraction"]-vol] +
                        [(c["bound"]-v)/c["bound"] for c, (v, _) in zip(case["constraints"], cs)])
    def jac(x):
        _, _, cs, _, vg = evaluate(x)
        return np.array([-vg] + [-g/c["bound"] for c, (_, g) in zip(case["constraints"], cs)])
    def record(x):
        f, _, cs, volume, _ = evaluate(x)
        history.append({"compliance": f, "volume_fraction": volume,
                        **{c["name"]: value for c, (value, _) in zip(case["constraints"], cs)}})
    record(x0)
    result = minimize(objective, x0, jac=True, method="SLSQP", bounds=[(.001, 1)]*len(x0),
                      constraints=[{"type": "ineq", "fun": bounds, "jac": jac}],
                      callback=record, options={"maxiter": iterations, "ftol": 1e-10})
    f, _, cs, volume, _ = problem.evaluate(result.x)
    report = {"method": "bounded_2d_q1_slsqp_pilot", "success": bool(result.success),
              "message": str(result.message), "iterations": int(result.nit),
              "initial_compliance": scale, "compliance": f, "volume_fraction": volume,
              "constraints": [{"name": c["name"], "case": c["case"], "units": c.get("units"), "value": v,
                               "bound": c["bound"], "residual": v-c["bound"]}
                              for c, (v, _) in zip(case["constraints"], cs)],
              "design": result.x.tolist()}
    return report, history


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case", type=Path)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--iterations", type=int, default=200)
    args = p.parse_args()
    case = json.loads(args.case.read_text())
    report, _ = optimize(case, args.iterations)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(json.dumps({k:v for k,v in report.items() if k != "design"}, indent=2))


if __name__ == "__main__":
    main()

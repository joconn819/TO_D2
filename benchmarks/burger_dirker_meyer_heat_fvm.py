#!/usr/bin/env python3
"""Bounded cell-centered finite-volume reference for Burger–Dirker–Meyer heat."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import LinearOperator, cg


class Cube:
    def __init__(self, n, ratio=500., sink_width=.1):
        if n not in (10, 20, 40, 50) or ratio <= 1:
            raise ValueError("reference is bounded to 10³, 20³, 40³ or 50³ cells and ratio > 1")
        self.n, self.ratio, self.h = n, ratio, 1/n
        ids = np.arange(n**3).reshape(n, n, n)
        self.size = n**3
        self.left = np.concatenate([ids[:-1, :, :].ravel(), ids[:, :-1, :].ravel(),
                                    ids[:, :, :-1].ravel()])
        self.right = np.concatenate([ids[1:, :, :].ravel(), ids[:, 1:, :].ravel(),
                                     ids[:, :, 1:].ravel()])
        lower, upper = .5-sink_width/2, .5+sink_width/2
        edges = np.arange(n+1)/n
        overlap = np.maximum(0., np.minimum(edges[1:], upper)-np.maximum(edges[:-1], lower))*n
        fraction = overlap[:, None]*overlap[None, :]
        self.sink = ids[:, :, 0][fraction > 1e-14]
        self.sink_fraction = fraction[fraction > 1e-14]
        if not self.sink.size:
            raise ValueError("empty sink patch")

    def evaluate(self, theta, penalty, include_state=False):
        theta = np.asarray(theta)
        if theta.shape != (self.size,) or np.any((theta < 0) | (theta > 1)):
            raise ValueError("invalid design")
        power = theta**penalty
        k = 1 + (self.ratio-1)*power
        dk = (self.ratio-1)*penalty*theta**(penalty-1)
        a, b = k[self.left], k[self.right]
        face = 2*a*b/(a+b)*self.h
        boundary = 2*k[self.sink]*self.h*self.sink_fraction
        rows = np.concatenate((self.left, self.right, self.left, self.right, self.sink))
        cols = np.concatenate((self.left, self.right, self.right, self.left, self.sink))
        vals = np.concatenate((face, face, -face, -face, boundary))
        matrix = coo_matrix((vals, (rows, cols)), shape=(self.size, self.size)).tocsr()
        rhs = (1-power)*self.h**3
        diagonal = matrix.diagonal()
        preconditioner = LinearOperator(matrix.shape, matvec=lambda x: x/diagonal)

        def solve(load):
            solution, info = cg(matrix, load, M=preconditioner, rtol=1e-11,
                                atol=0., maxiter=5000)
            residual = np.linalg.norm(matrix @ solution-load)/max(np.linalg.norm(load), 1e-30)
            if info or residual > 2e-10:
                raise ArithmeticError(f"CG failed: {info}, {residual}")
            return solution, residual

        temperature, residual = solve(rhs)
        adjoint, adjoint_residual = solve(np.full(self.size, 1/self.size))
        objective = float(temperature.mean())
        # d(Tmean)/dtheta = lambda^T (db/dtheta - dA/dtheta T).
        gradient = -adjoint*penalty*theta**(penalty-1)*self.h**3
        product = ((adjoint[self.left]-adjoint[self.right]) *
                   (temperature[self.left]-temperature[self.right]))
        np.add.at(gradient, self.left, -product * 2*b*b/(a+b)**2*self.h*dk[self.left])
        np.add.at(gradient, self.right, -product * 2*a*a/(a+b)**2*self.h*dk[self.right])
        np.add.at(gradient, self.sink,
                  -adjoint[self.sink]*temperature[self.sink]*2*self.h*dk[self.sink]*self.sink_fraction)
        heat = float(rhs.sum())
        sink_heat = float(np.sum(boundary*temperature[self.sink]))
        diagnostics = dict(
            peak_temperature=float(temperature.max()), generated_heat=heat,
            sink_heat=sink_heat, relative_balance=abs(heat-sink_heat)/max(heat, 1e-30),
            state_residual=residual, adjoint_residual=adjoint_residual)
        if include_state:
            diagnostics["temperature"] = temperature.reshape((self.n,)*3)
        return objective, gradient, diagnostics


def project(values, volume):
    clipped = np.clip(values, 0., 1.)
    if clipped.mean() <= volume:
        return clipped
    lo, hi = float(values.min()-1), float(values.max())
    for _ in range(70):
        mid = (lo+hi)/2
        if np.clip(values-mid, 0., 1.).mean() > volume:
            lo = mid
        else:
            hi = mid
    return np.clip(values-hi, 0., 1.)


class MovingAsymptotes:
    """Single-volume-constraint separable MMA subproblem."""

    def __init__(self, size, volume):
        self.volume = volume
        self.previous = None
        self.older = None
        self.low = np.full(size, -.15)
        self.high = np.full(size, .15)

    def step(self, x, gradient):
        if self.older is None:
            self.low, self.high = x-.15, x+.15
        else:
            trend = (x-self.previous)*(self.previous-self.older)
            factor = np.where(trend > 0, 1/.85, np.where(trend < 0, .85, 1.))
            self.low = x-factor*(self.previous-self.low)
            self.high = x+factor*(self.high-self.previous)
            self.low = np.clip(self.low, x-10., x-.01)
            self.high = np.clip(self.high, x+.01, x+10.)
        low, high = self.low, self.high
        alpha = np.maximum.reduce((np.zeros_like(x), x-.1, low+.1*(x-low)))
        beta = np.minimum.reduce((np.ones_like(x), x+.1, high-.1*(high-x)))
        scale = max(float(np.max(abs(gradient))), 1e-30)
        regularizer = 1e-8*scale
        p = (np.maximum(gradient, 0.)+regularizer)*(high-x)**2
        q = (np.maximum(-gradient, 0.)+regularizer)*(x-low)**2
        # Reciprocal approximation to the volume inequality.
        pv = (high-x)**2 / x.size

        def candidate(multiplier):
            sp = np.sqrt(p+multiplier*pv)
            sq = np.sqrt(q)
            return np.clip((sp*low+sq*high)/(sp+sq), alpha, beta)

        def constraint(y):
            return (x.mean()-self.volume +
                    np.sum(pv/(high-y)-pv/(high-x)))

        y = candidate(0.)
        if constraint(y) > 0:
            lo, hi = 0., scale*x.size
            for _ in range(80):
                if constraint(candidate(hi)) <= 0:
                    break
                hi *= 2
            else:
                raise ArithmeticError("MMA volume subproblem is infeasible")
            for _ in range(60):
                mid = (lo+hi)/2
                if constraint(candidate(mid)) > 0:
                    lo = mid
                else:
                    hi = mid
            y = candidate(hi)
        self.older, self.previous = self.previous, x.copy()
        if y.mean() > self.volume+1e-10:
            raise ArithmeticError("MMA volume violation")
        return y


def run(n, updates, optimizer="projected"):
    problem = Cube(n)
    volume = .1
    theta = np.full(problem.size, volume)
    mma = MovingAsymptotes(problem.size, volume) if optimizer == "mma" else None
    rng = np.random.default_rng(17)
    probe = rng.uniform(.05, .2, problem.size)
    direction = rng.normal(size=problem.size)
    direction /= np.linalg.norm(direction)
    _, gradient, _ = problem.evaluate(probe, 2.)
    h = 1e-5
    fd = (problem.evaluate(probe+h*direction, 2.)[0] -
          problem.evaluate(probe-h*direction, 2.)[0])/(2*h)
    gradient_error = abs(fd-gradient @ direction)/max(abs(fd), 1e-12)
    if gradient_error > 1e-5:
        raise ArithmeticError(f"gradient check failed: {gradient_error}")
    history = []
    for iteration in range(updates+1):
        penalty = 1 + 2*iteration/updates
        value, gradient, diagnostics = problem.evaluate(theta, penalty)
        history.append(dict(iteration=iteration, penalty=penalty, mean_temperature=value,
                            volume=float(theta.mean()), **diagnostics))
        if iteration == updates:
            break
        if mma is not None:
            theta = mma.step(theta, gradient)
            continue
        step = 1/max(float(np.max(abs(gradient))), 1e-30)
        for _ in range(30):
            candidate = project(theta-step*gradient, volume)
            trial = problem.evaluate(candidate, penalty)[0]
            if trial <= value + 1e-4*float(gradient @ (candidate-theta)):
                theta = candidate
                break
            step *= .5
        else:
            raise ArithmeticError("projected line search failed")
    return dict(reference="cell_centered_fvm_"+optimizer, grid=n, updates=updates,
                conductivity_ratio=500., volume_limit=volume, sink_width=.1,
                gradient_relative_error=gradient_error, history=history,
                final_density=theta.tolist())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", type=int, choices=(10, 20, 40, 50), default=10)
    parser.add_argument("--updates", type=int, default=60)
    parser.add_argument("--optimizer", choices=("projected", "mma"), default="projected")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not 1 <= args.updates <= 60:
        parser.error("updates must be between 1 and 60")
    result = run(args.grid, args.updates, args.optimizer)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({k: v for k, v in result.items() if k not in ("history", "final_density")}))


if __name__ == "__main__":
    main()

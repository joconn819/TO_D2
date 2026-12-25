#!/usr/bin/env python3
"""Bounded OC pilot with robust projection and RAMP material interpolation."""
import argparse
import json
from pathlib import Path
import tempfile

import numpy as np
from scipy.optimize import brentq

from adaptive_optimized_ladder import native
from adaptive_projected_lbfgs import project
from worst_case_elasticity_2d import filter_matrix


def heaviside(z, eta, beta=8.):
    den = np.tanh(beta*eta)+np.tanh(beta*(1-eta))
    t = np.tanh(beta*(z-eta))
    return (np.tanh(beta*eta)+t)/den, beta*(1-t*t)/den


def study(executable, directory, elastic, controlled, budget=240, line_search=False):
    nx, ny = (32, 16) if elastic else (16, 16)
    width = 2. if elastic else 1.
    mesh = dict(nx=nx, ny=ny, width=width, height=1., roles=[0]*(nx*ny),
                filter_radius=.075)
    case = dict(mesh=mesh, optimization=dict(filter_radius=.075))
    filt, _ = filter_matrix(case)
    physics = "elasticity" if elastic else "heat"
    material = (dict(young_modulus=1., void_modulus=.001, poisson_ratio=.3,
                     vertical_traction=-1.) if elastic else
                dict(conductivity=1., void_conductivity=.001, source=1.))

    def volume(x):
        return float(heaviside(filt @ x, .4)[0].mean())

    def evaluate(x):
        z = filt @ x
        rho, derivative = heaviside(z, .6)
        _, volume_derivative = heaviside(z, .4)
        # The transfer evaluator uses SIMP. Match RAMP stiffness by passing
        # its cube-root equivalent density through an identity filter.
        fraction = rho/(1+2.4*(1-rho))
        effective = np.maximum(.001, np.cbrt(fraction))
        chain = np.where(fraction > 1e-9,
                         (1+2.4)/(3*np.maximum(fraction, 1e-9)**(2/3)*(1+2.4*(1-rho))**2), 0.)
        request = dict(mesh, **material, filter_radius=.25*min(width/nx, 1/ny),
                       design=effective.tolist(), policy="uniform")
        state = native(executable, request, physics, directory)
        gradient = filt.T @ (np.asarray(state["gradient"])*chain*derivative)
        vg = np.asarray(filt.T @ volume_derivative)/len(x)
        return state["compliance"], np.asarray(gradient), vg

    initial = brentq(lambda t: float(heaviside(np.array(t), .4)[0])-.4, .001, 1.)
    x = np.full(nx*ny, initial)
    value, gradient, vg = evaluate(x)
    # Check the complete projected RAMP chain at a nonuniform design.
    probe = x+.015*np.sin(np.arange(len(x)))
    direction = np.cos(np.arange(len(x))*.71)
    direction /= np.linalg.norm(direction)
    _, pg, pv = evaluate(probe)
    h = 1e-5
    fd = (evaluate(probe+h*direction)[0]-evaluate(probe-h*direction)[0])/(2*h)
    vfd = (volume(probe+h*direction)-volume(probe-h*direction))/(2*h)
    gradient_error = abs(pg @ direction-fd)/max(1., abs(fd))
    if gradient_error > 3e-5 or abs(pv @ direction-vfd) > 1e-8:
        raise ValueError("projected RAMP chain rule failed")
    scale = value
    factors = np.ones_like(x)
    previous_step, last_step = np.zeros_like(x), np.zeros_like(x)
    history = []
    evaluations = 1
    for iteration in range(budget):
        # Project onto the tangent approximation of the nonlinear volume.
        residual = float(np.max(abs(x-project(x-gradient/scale, vg, float(vg @ x)))))
        row = dict(compliance=value, volume=volume(x), projected_residual=residual)
        history.append(row)
        if abs(row["volume"]-.4) > 1e-8:
            raise ValueError("projected volume failed")
        if iteration and history[-2]["max_change"] <= .01+1e-12 and residual <= .01:
            reason = "change_and_stationarity"
            break
        if evaluations >= budget:
            reason = "evaluation_limit"
            break
        if controlled and iteration:
            reverse = previous_step*last_step < -1e-12
            factors = np.where(reverse, np.maximum(.1, .5*factors), np.minimum(1., 1.05*factors))
            row.update(reversed_cells=int(reverse.sum()), minimum_move_factor=float(factors.min()))
        lo, hi = np.maximum(.001, x-.1*factors), np.minimum(1., x+.1*factors)

        def candidate(multiplier):
            return np.clip(x*np.sqrt(np.maximum(-gradient, 1e-30)/(multiplier*vg)), lo, hi)

        upper = 1.
        while volume(candidate(upper)) > .4:
            upper *= 2
            if upper > 1e30:
                raise ValueError("volume multiplier not bracketed")
        multiplier = brentq(lambda m: volume(candidate(m))-.4, 1e-30, upper, xtol=1e-30)
        trial = candidate(multiplier)
        if line_search:
            direction = trial-x
            accepted = False
            for backtrack in range(20):
                step = .5**backtrack
                raw = x+step*direction
                shifted = lambda shift: np.clip(raw+shift, lo, hi)
                shift = brentq(lambda t: volume(shifted(t))-.4, -1., 1., xtol=1e-14)
                trial = shifted(shift)
                slope = float(gradient @ (trial-x))
                if slope >= 0:
                    continue
                if evaluations >= budget:
                    break
                next_value, next_gradient, next_vg = evaluate(trial)
                evaluations += 1
                if next_value <= value+1e-4*slope:
                    accepted = True
                    row["backtracks"] = backtrack
                    break
            if not accepted:
                reason = "evaluation_limit" if evaluations >= budget else "line_search_limit"
                break
        row["max_change"] = float(np.max(abs(trial-x)))
        previous_step, last_step = last_step, trial-x
        x = trial
        if line_search:
            value, gradient, vg = next_value, next_gradient, next_vg
        else:
            value, gradient, vg = evaluate(x)
            evaluations += 1
    return dict(stop_reason=reason, gradient_relative_error=float(gradient_error),
                evaluations=evaluations, design=x.tolist(), history=history)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--mode", choices=("fixed", "controlled", "line-search", "both"), default="both")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temporary:
        results = {}
        for elastic in (False, True):
            for mode in ("fixed", "controlled", "line-search"):
                key = f"{'elasticity' if elastic else 'heat'}-{mode}"
                if args.mode != "both" and args.mode != mode:
                    continue
                results[key] = study(args.executable.resolve(), Path(temporary), elastic,
                                     mode == "controlled", line_search=mode == "line-search")
                print(key, results[key]["stop_reason"], len(results[key]["history"]), flush=True)
    args.output.write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")

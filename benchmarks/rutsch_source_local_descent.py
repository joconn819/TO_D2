#!/usr/bin/env python3
"""Bounded feasible descent using individual source-bracket constraints."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize

from rutsch_local_linearization import linearize
from rutsch_volume_al_pilot import Pilot
from rutsch_refined_state import RefinedPilot
from rutsch_source_projection_sdm import SourceProjectionPilot, design_minimum
from check_rutsch_volume_pilot import check_data


def polish_dual(gradient, jac, target, lo, hi, initial):
    """Coordinate minimization of the bounded quadratic subproblem dual."""
    lam = np.maximum(0., initial.copy())
    lag = gradient+lam @ jac
    previous_error = float("inf")
    stalled = 0
    for _ in range(5):
        residual = jac @ np.clip(-lag, lo, hi)-target
        error = np.where(lam > 1e-12, abs(residual), np.maximum(residual, 0.))
        if np.max(error) <= 1e-8:
            break
        current_error = float(np.max(error))
        stalled = stalled+1 if current_error >= previous_error*(1.-1e-8) else 0
        previous_error = current_error
        if stalled >= 10:
            break
        # Correct the most violated dual coordinates first.
        for i in np.argsort(error)[::-1]:
            row = jac[i]
            base = lag-lam[i]*row
            def residual_at(value):
                return float(row @ np.clip(-base-value*row, lo, hi)-target[i])
            if residual_at(0.) <= 0.:
                value = 0.
            else:
                upper = max(1., lam[i])
                while residual_at(upper) > 0. and upper < 1e12:
                    upper *= 2.
                if residual_at(upper) > 0.:
                    continue
                value = brentq(residual_at, 0., upper, xtol=1e-12)
            lag = base+value*row
            lam[i] = value
    return lam


def solve_dual(gradient, jac, target, lo, hi):
    """Solve the small dual, retrying with SLSQP on inaccurate feasibility."""
    def dual(lam):
        d = np.clip(-gradient-lam @ jac, lo, hi)
        return -float(gradient @ d+.5*(d @ d)+lam @ (jac @ d-target)), -(jac @ d-target)

    def violation(lam):
        d = np.clip(-gradient-lam @ jac, lo, hi)
        return float(np.max(jac @ d-target))

    bounds = [(0., None)]*len(jac)
    fit = minimize(dual, np.zeros(len(jac)), jac=True, method="L-BFGS-B",
                   bounds=bounds, options=dict(maxiter=150, ftol=1e-14, gtol=1e-9))
    lam = fit.x
    if violation(lam) > 1e-7:
        retry = minimize(dual, lam, jac=True, method="SLSQP", bounds=bounds,
                         options=dict(maxiter=1000, ftol=1e-14))
        candidate = retry.x
        if violation(candidate) < violation(lam):
            lam = candidate
    if violation(lam) > 1e-5:
        candidate = polish_dual(gradient, jac, target, lo, hi, lam)
        if violation(candidate) < violation(lam):
            lam = candidate
    return lam


class RefinedSourceProjectionPilot(SourceProjectionPilot, RefinedPilot):
    """Source projection with extended-residual state and adjoint solves."""


def run(seed, stress_only=False, correction=False, padding="zero_exterior",
        stress_limit=70., displacement_limit=.003, trust_region=False,
        max_evaluations=None, load_pad_exclusion=False, checkpoint_file=None, refined=False,
        source_inverse=False):
    if max_evaluations is not None and max_evaluations < 16:
        raise ValueError("max_evaluations must be at least 16")
    data = json.loads(seed.read_text())
    if data["grid"] != [200, 200] or data["stiffness_floor"] != 0. or data["padding"] not in ("active", "zero_exterior", "boundary_solid"):
        raise ValueError("requires an exact-stiffness source seed")
    source_inverse = source_inverse or data.get("projection") == "source_inverse"
    lower = design_minimum(5.) if source_inverse else 1e-9
    if source_inverse:
        if padding != "active":
            raise ValueError("source inverse currently requires active-normalized filtering")
        pilot = (RefinedSourceProjectionPilot if refined else SourceProjectionPilot)(200)
        pilot.stress_limit, pilot.displacement_limit = stress_limit, displacement_limit
    else:
        pilot = (RefinedPilot if refined else Pilot)(200, 0., padding, stress_limit, displacement_limit)
    load_pad_exclusion = load_pad_exclusion or data.get("stress_exclusion") == "load_square_0.2"
    if load_pad_exclusion:
        centers = (pilot.model.origins+.5)/200
        in_pad = ((centers[:, 0] >= .8) & (centers[:, 1] >= .2) &
                  (centers[:, 1] <= .4))
        pilot.stress_cells &= ~in_pad
        pilot.nstress = int(pilot.stress_cells.sum())
    x = np.asarray(data["design"], dtype=float)
    if x.shape != (pilot.ns,) or np.any(~np.isfinite(x)) or np.any(x < 1e-9) or np.any(x > 1.):
        raise ValueError("invalid seed")
    x = np.maximum(x, lower)
    penalties = np.ones(pilot.nstress+pilot.nd)
    multipliers = np.zeros_like(penalties)
    evaluations = 0
    history = []
    attempts = []
    reason = "no_feasible_descent"

    def record(stop_reason):
        return dict(grid=[200, 200], stiffness_floor=0., padding=padding,
                    projection="source_inverse" if source_inverse else "physical_floor_offset",
                    stress_exclusion="load_square_0.2" if load_pad_exclusion else "edge_band",
                    stress_limit=stress_limit, displacement_limit=displacement_limit,
                    state_precision="extended_residual_refinement" if refined else "double",
                    restoration_fraction=restoration_fraction,
                    method=("local_trust_region_quadratic_descent" if trust_region else
                            "local_linearized_feasible_descent"), second_order_correction=correction,
                    constrained_families=(["stress"] if stress_only else ["stress", "displacement"]),
                    evaluation_cap=max_evaluations, evaluations=evaluations, stop_reason=stop_reason,
                    seed=str(seed), history=history, attempts=attempts, design=x.tolist(), **metrics)

    def save_checkpoint():
        if checkpoint_file is not None:
            temporary = checkpoint_file.with_name(checkpoint_file.name + ".tmp")
            temporary.write_text(json.dumps(record("checkpoint"), allow_nan=False) + "\n")
            temporary.replace(checkpoint_file)

    def verify_reassembly(design, measures):
        check_data(dict(grid=[200, 200], stiffness_floor=0., padding=padding,
                        projection="source_inverse" if source_inverse else "physical_floor_offset",
                        stress_exclusion="load_square_0.2" if load_pad_exclusion else "edge_band",
                        stress_limit=stress_limit, displacement_limit=displacement_limit,
                        history=[dict(beta=5.)], design=design, **measures))

    def exhausted():
        return max_evaluations is not None and evaluations >= max_evaluations

    def evaluate(y):
        nonlocal evaluations
        if exhausted():
            raise RuntimeError("evaluation limit")
        evaluations += 1
        _, g, metrics = pilot.evaluate(y, 5., multipliers, penalties, False)
        return g[:pilot.nstress] if stress_only else g, metrics

    g, metrics = evaluate(x)
    restoration_fraction = 0.
    if np.max(g) > 0.:
        # Recheck the seed under the selected filter and count restoration
        # evaluations against the same budget as descent.
        base = x.copy()
        low, high = 0., 1.
        solid_g, solid_metrics = evaluate(np.ones_like(x))
        if np.max(solid_g) > 0.:
            raise ValueError("solid anchor is infeasible")
        x, g, metrics = np.ones_like(x), solid_g, solid_metrics
        for _ in range(12):
            alpha = (low+high)/2
            trial = base+alpha*(1.-base)
            trial_g, trial_metrics = evaluate(trial)
            if np.max(trial_g) <= 0.:
                high, x, g, metrics = alpha, trial, trial_g, trial_metrics
            else:
                low = alpha
        restoration_fraction = high
    history.append(dict(beta=5., evaluation=evaluations, **metrics))
    if refined:
        verify_reassembly(x, metrics)
    save_checkpoint()
    trust, inverse_curvature = .1, 1.
    iteration = 0
    while True:
        if exhausted():
            reason = "evaluation_limit"
            break
        obj, jac, selected, metrics = linearize(pilot, x, .01, stress_only)
        evaluations += 1
        objective_scale = max(np.max(abs(obj)), 1e-30)
        obj *= (inverse_curvature if trust_region else 1.) / objective_scale
        scales = np.maximum(np.max(abs(jac), axis=1), 1e-30) if len(jac) else np.empty(0)
        jac = jac/scales[:, None]
        accepted = False
        moves = (trust, trust/4, trust/16, trust/64) if trust_region else (.02, .005, .001, .0002, .00005)
        for move in moves:
            lo, hi = np.maximum(lower-x, -move), np.minimum(1.-x, move)
            target = (-max(1e-8, .1*move**2)-selected)/scales
            if len(jac):
                lam = solve_dual(obj, jac, target, lo, hi)
                direction = np.clip(-obj-lam @ jac, lo, hi)
                linear_error = float(np.max(jac @ direction-target))
                # The dual is solved in scaled coordinates. Allow an inexact
                # proposal here; the original constraints are checked on
                # every trial before any design is accepted.
                if linear_error > 1e-5:
                    attempts.append(dict(iteration=iteration, move=move, linear_error=linear_error,
                                         reason="linear_infeasibility"))
                    continue
            else:
                direction = np.clip(-obj, lo, hi)
            slope = float(obj @ direction)
            if slope >= -1e-12:
                attempts.append(dict(iteration=iteration, move=move, slope=slope, reason="no_descent"))
                continue
            # Backtrack to the resolution of the objective. A fixed eight
            # trials can miss feasible steps near active constraints.
            for power in range(np.finfo(float).nmant + 1):
                if exhausted():
                    break
                step = .5**power
                if -step*slope*objective_scale <= np.finfo(float).eps*abs(metrics["volume"]):
                    break
                trial = x+step*direction
                if np.array_equal(trial, x):
                    break
                trial_g, trial_metrics = evaluate(trial)
                if correction:
                    for _ in range(2):
                        if np.max(trial_g) <= 0. or exhausted():
                            break
                        _, cj, cv, _ = linearize(pilot, trial, .01, stress_only)
                        evaluations += 1
                        if exhausted():
                            break
                        cs = np.maximum(np.max(abs(cj), axis=1), 1e-30)
                        cj = cj/cs[:, None]
                        ct = (-1e-8-cv)/cs
                        clo, chi = lower-trial, 1.-trial
                        lam = solve_dual(np.zeros_like(x), cj, ct, clo, chi)
                        trial = np.clip(trial+np.clip(-lam @ cj, clo, chi), lower, 1.)
                        trial_g, trial_metrics = evaluate(trial)
                actual_slope = float(obj @ (trial-x))
                if (np.max(trial_g) <= 0. and actual_slope < 0. and
                        trial_metrics["volume"] < metrics["volume"] and
                        trial_metrics["volume"] <= metrics["volume"]+1e-4*actual_slope*objective_scale):
                    if refined:
                        try:
                            verify_reassembly(trial, trial_metrics)
                        except (ValueError, RuntimeError) as error:
                            attempts.append(dict(iteration=iteration, move=move, step=step,
                                                 reason="independent_reassembly_failed", detail=str(error)))
                            continue
                    x, g, metrics = trial, trial_g, trial_metrics
                    history.append(dict(beta=5., evaluation=evaluations, step=step, **metrics))
                    save_checkpoint()
                    if trust_region:
                        trust = min(.2, 1.25*move) if power == 0 else max(.0001, move*.8)
                        inverse_curvature = (min(1000., inverse_curvature*1.5) if power == 0
                                             else max(.25, inverse_curvature*.5))
                    accepted = True
                    break
            if not accepted:
                attempts.append(dict(iteration=iteration, move=move, reason="line_search_failed"))
            if accepted or exhausted():
                break
        if not accepted:
            reason = "evaluation_limit" if exhausted() else "no_feasible_descent"
            break
        iteration += 1
        if (len(history) >= 3 and
                history[-3]["volume"]-history[-1]["volume"] <=
                1e-12*max(1., abs(history[-1]["volume"]))):
            reason = "numerical_stagnation"
            break
    return record(reason)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=Path)
    parser.add_argument("--stress-only", action="store_true")
    parser.add_argument("--correction", action="store_true")
    parser.add_argument("--trust-region", action="store_true")
    parser.add_argument("--refined", action="store_true", help="Refine state and adjoint residuals")
    parser.add_argument("--source-inverse", action="store_true", help="Use the source projection and its inverse density bound")
    parser.add_argument("--load-pad-exclusion", action="store_true",
                        help="Exclude the 0.2 by 0.2 load neighborhood from stress limits")
    parser.add_argument("--max-evaluations", type=int, default=None,
                        help="Optional evaluation cap; default runs until descent stops")
    parser.add_argument("--checkpoint-file", type=Path,
                        help="Save each accepted design for a later run using it as the seed")
    parser.add_argument("--padding", choices=("active", "zero_exterior", "boundary_solid"), default="zero_exterior")
    parser.add_argument("--stress-limit", type=float, default=70.)
    parser.add_argument("--displacement-limit", type=float, default=.003)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.seed, args.stress_only, args.correction, args.padding,
                                           args.stress_limit, args.displacement_limit,
                                           args.trust_region, args.max_evaluations,
                                           args.load_pad_exclusion, args.checkpoint_file,
                                           args.refined, args.source_inverse), indent=2,
                                     allow_nan=False)+"\n")

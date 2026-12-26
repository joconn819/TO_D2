"""Interior-point continuation for the source-grid local response constraints."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from rutsch_volume_al_pilot import Pilot
from rutsch_refined_state import RefinedPilot


def barrier_terms(g, mu, join, penalty=0., margin=0.):
    slack = -g
    safe = np.maximum(slack, join)
    delta = (slack-safe)/join
    violation = np.maximum(g+margin, 0.)
    value = mu*float(np.sum(-np.log(safe)-delta+.5*delta**2))
    return value+.5*penalty*float(violation @ violation), mu*(1.-delta)/safe+penalty*violation


def check_gradient(refined=False):
    pilot = (RefinedPilot if refined else Pilot)(20, 1e-5, "active")
    x = .65+.04*np.sin(.31*np.arange(pilot.ns))
    direction = np.cos(.37*np.arange(pilot.ns))
    zeros = np.zeros(pilot.nstress+pilot.nd)
    ones = np.ones_like(zeros)
    def evaluate(y, gradient=False):
        _, g, metrics = pilot.evaluate(y, 5., zeros, ones, False)
        value, weights = barrier_terms(g, 1e-6, .01, 10., .01)
        if gradient:
            return pilot.evaluate(y, 5., weights-g, ones, True, True)[1]
        return metrics["volume"]+value
    analytic = evaluate(x, True) @ direction
    h = 1e-5
    finite = (evaluate(x+h*direction)-evaluate(x-h*direction))/(2*h)
    error = abs(finite-analytic)/max(1., abs(finite), abs(analytic))
    if error > 2e-5:
        raise ValueError(f"barrier gradient mismatch {error}")
    return float(error)


def run(seed, output, load_pad_exclusion=False, resume_from=None, refined=False,
        design_minimum=1e-9):
    data = json.loads(seed.read_text())
    if data["grid"] != [200, 200] or data["stiffness_floor"] != 0.:
        raise ValueError("requires the exact-stiffness source grid")
    pilot = (RefinedPilot if refined else Pilot)(
        200, 0., data["padding"], data.get("stress_limit", 70.),
        data.get("displacement_limit", .003))
    load_pad_exclusion = load_pad_exclusion or data.get("stress_exclusion") == "load_square_0.2"
    if load_pad_exclusion:
        centers = (pilot.model.origins+.5)/200
        pilot.stress_cells &= ~((centers[:, 0] >= .8) & (centers[:, 1] >= .2) &
                               (centers[:, 1] <= .4))
        pilot.nstress = int(pilot.stress_cells.sum())
    x = np.asarray(data["design"], dtype=float)
    if x.shape != (pilot.ns,) or np.any(~np.isfinite(x)) or np.any(x < 1e-9) or np.any(x > 1.):
        raise ValueError("invalid seed")
    if not 1e-9 <= design_minimum < 1.:
        raise ValueError("invalid design minimum")
    zeros = np.zeros(pilot.nstress+pilot.nd)
    ones = np.ones_like(zeros)
    _, _, initial = pilot.evaluate(x, 5., zeros, ones, False)
    best = (x.copy(), initial.copy()) if initial["maximum_violation"] == 0. else None
    x = np.maximum(x, design_minimum)
    history = []
    evaluations = 0
    first_stage = 0
    identity = hashlib.sha256(seed.read_bytes()).hexdigest()
    schedule = ((1e-5, 1e-6, 1e-2, 10., 1e-3),
                (1e-7, 1e-7, 3e-3, 100., 3e-4),
                (1e-9, 1e-8, 1e-3, 1e3, 1e-4),
                (0., 1e-9, 3e-4, 1e4, 5e-5),
                (0., 1e-9, 3e-4, 1e6, 2e-5))
    if refined:
        schedule = ((0., 1e-9, 3e-4, 1e3, 5e-4),
                    (0., 1e-9, 3e-4, 1e4, 2e-4),
                    (0., 1e-9, 3e-4, 1e5, 5e-5),
                    (0., 1e-9, 3e-4, 1e6, 2e-5))
    progress_file = output.with_name(output.name + ".progress.json")
    if resume_from:
        progress = json.loads(resume_from.read_text())
        if (progress["seed_identity"] != identity or
                progress["load_pad_exclusion"] != load_pad_exclusion or
                progress.get("refined", False) != refined or
                progress.get("design_minimum", 1e-9) != design_minimum):
            raise ValueError("continuation checkpoint identity mismatch")
        x = np.asarray(progress["design"], dtype=float)
        first_stage = progress["next_stage"]
        history = progress["history"]
        if (x.shape != (pilot.ns,) or np.any(~np.isfinite(x)) or
                np.any(x < 1e-9) or np.any(x > 1.) or
                not 0 <= first_stage <= len(schedule) or len(history) != first_stage):
            raise ValueError("invalid continuation checkpoint")
        evaluations = progress["evaluations"]
        if progress["best"] is not None:
            best = (np.asarray(progress["best"]["design"]), progress["best"]["metrics"])
    # Stabilize the intermediate states, then verify every accepted field
    # against the original zero-floor stiffness.
    for stage, (floor, mu, join, penalty, margin) in enumerate(schedule):
        if stage < first_stage:
            continue
        pilot.stiffness_floor = floor
        cache_x = cache_value = None

        def objective(y):
            nonlocal evaluations, best, cache_x, cache_value
            if cache_x is not None and np.array_equal(y, cache_x):
                return cache_value
            evaluations += 1
            _, g, metrics = pilot.evaluate(y, 5., zeros, ones, False)
            barrier, weights = barrier_terms(g, mu, join, penalty, margin)
            # Pilot's AL adjoint accepts arbitrary nonnegative weights through
            # h=max(0, multiplier+g). Set h to the barrier derivative.
            _, gradient, _, _ = pilot.evaluate(y, 5., weights-g, ones, True, True)
            value = metrics["volume"]+barrier
            cache_x, cache_value = y.copy(), (value, gradient)
            return cache_value

        accepted_steps = 0
        def progress(y):
            nonlocal accepted_steps
            accepted_steps += 1
            if accepted_steps % 25 == 0:
                print(json.dumps(dict(stiffness_floor=floor, barrier=mu,
                                      accepted_steps=accepted_steps,
                                      evaluations=evaluations)), flush=True)

        fit = minimize(objective, x, jac=True, method="L-BFGS-B", callback=progress,
                       bounds=[(design_minimum, 1.)]*pilot.ns,
                       options=dict(maxiter=2147483647, maxfun=2147483647,
                                    ftol=1e-15 if refined else 1e-12,
                                    gtol=1e-11 if refined else 1e-8, maxls=80))
        if not np.all(np.isfinite(fit.x)):
            raise ValueError("nonfinite barrier iterate")
        x = fit.x
        _, g, metrics = pilot.evaluate(x, 5., zeros, ones, False)
        pilot.stiffness_floor = 0.
        _, _, exact = pilot.evaluate(x, 5., zeros, ones, False)
        if exact["maximum_violation"] == 0. and (best is None or exact["volume"] < best[1]["volume"]):
            best = (x.copy(), exact.copy())
        history.append(dict(beta=5., stiffness_floor=floor, exact=exact, penalty=penalty, margin=margin,
                            barrier=mu, join=join, iterations=int(fit.nit),
                            evaluations=evaluations, solver_message=str(fit.message), **metrics))
        print(json.dumps(history[-1]), flush=True)
        progress = dict(seed_identity=identity, load_pad_exclusion=load_pad_exclusion, refined=refined,
                        design_minimum=design_minimum,
                        next_stage=stage+1, design=x.tolist(), history=history,
                        evaluations=evaluations,
                        best=None if best is None else dict(design=best[0].tolist(), metrics=best[1]))
        temporary = progress_file.with_name(progress_file.name + ".tmp")
        temporary.write_text(json.dumps(progress, allow_nan=False)+"\n")
        temporary.replace(progress_file)
    if best is None:
        raise ValueError("no feasible barrier iterate")
    design, measures = best
    record = dict(grid=[200, 200], stiffness_floor=0., padding=data["padding"],
                  stress_exclusion="load_square_0.2" if load_pad_exclusion else "edge_band",
                  stress_limit=pilot.stress_limit, displacement_limit=pilot.displacement_limit,
                  method="local_penalized_barrier_continuation", seed=str(seed),
                  state_precision="extended_residual_refinement" if refined else "double",
                  design_minimum=design_minimum,
                  evaluations=evaluations, stop_reason="continuation_finished",
                  history=history, design=design.tolist(), **measures)
    output.write_text(json.dumps(record, allow_nan=False)+"\n")
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=Path, nargs="?")
    parser.add_argument("--load-pad-exclusion", action="store_true")
    parser.add_argument("--check-gradient", action="store_true")
    parser.add_argument("--refined", action="store_true", help="Refine state and adjoint residuals")
    parser.add_argument("--design-minimum", type=float, default=1e-9,
                        help="Temporary lower bound for the search variables")
    parser.add_argument("--resume-from", type=Path, help="Resume a completed continuation stage")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.check_gradient:
        print(json.dumps({"directional_error": check_gradient(args.refined)}))
    elif args.seed and args.output:
        run(args.seed, args.output, args.load_pad_exclusion, args.resume_from, args.refined,
            args.design_minimum)
    else:
        parser.error("seed and --output are required for optimization")

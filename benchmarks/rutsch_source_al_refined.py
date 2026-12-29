"""Augmented-Lagrangian refinement of the source-grid local constraints."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from check_rutsch_volume_pilot import check_data
from rutsch_refined_state import RefinedPilot
from rutsch_source_projection_sdm import SourceProjectionPilot, design_minimum


class RefinedSourceProjectionPilot(SourceProjectionPilot, RefinedPilot):
    """Use the source projection with extended-residual solves."""


def run(seed, kkt_file, output):
    data = json.loads(seed.read_text())
    audit = json.loads(kkt_file.read_text())
    check_data(data)
    source_inverse = data.get("projection") == "source_inverse"
    if source_inverse:
        if data["padding"] != "active":
            raise ValueError("source inverse requires active-normalized filtering")
        p = RefinedSourceProjectionPilot(200)
        p.stress_limit = data.get("stress_limit", 70.)
        p.displacement_limit = data.get("displacement_limit", .003)
    else:
        p = RefinedPilot(200, 0., data["padding"], data.get("stress_limit", 70.),
                         data.get("displacement_limit", .003))
    lower = design_minimum(5.) if source_inverse else 1e-9
    if data.get("stress_exclusion") == "load_square_0.2":
        c = (p.model.origins+.5)/200
        p.stress_cells &= ~((c[:, 0] >= .8) & (c[:, 1] >= .2) & (c[:, 1] <= .4))
        p.nstress = int(p.stress_cells.sum())
    x = np.asarray(data["design"], dtype=float)
    scale = audit["objective_gradient_scale"]
    tol = audit["active_tolerance"]
    lam = np.zeros(p.nstress+p.nd)
    _, g, metrics = p.evaluate(x, 5., lam, np.ones_like(lam), False)
    selected = np.r_[np.flatnonzero(g[:p.nstress] >= -tol),
                     p.nstress+np.flatnonzero(g[p.nstress:] >= -tol)]
    fitted = np.asarray(audit["fitted_multipliers"])
    if (len(selected) != len(fitted) or scale <= 0. or
            abs(metrics["volume"]-audit["volume"]) > 1e-8):
        raise ValueError("KKT audit does not match seed")
    lam[selected] = fitted*scale
    best = (x.copy(), metrics.copy()) if metrics["maximum_violation"] == 0. else None
    penalty = scale if source_inverse else 1.
    history = []
    previous_violation = float("inf")
    identity = hashlib.sha256(seed.read_bytes()).hexdigest()
    progress = output.with_name(output.name+".progress.json")
    reason = "numerical_stagnation"
    while True:
        penalties = np.full_like(lam, penalty)
        def objective(y):
            value, gradient = p.evaluate(y, 5., lam, penalties)
            return value/scale, gradient/scale
        fit = minimize(objective, x, jac=True, method="L-BFGS-B",
                       bounds=[(lower, 1.)]*p.ns,
                       options=dict(ftol=1e-15, gtol=1e-9, maxls=80,
                                    maxiter=2147483647, maxfun=2147483647))
        if not np.all(np.isfinite(fit.x)):
            raise ValueError("nonfinite augmented-Lagrangian iterate")
        new_x = fit.x
        _, g, metrics = p.evaluate(new_x, 5., lam, penalties, False)
        new_lam = np.maximum(0., lam+penalty*g)
        _, grad = p.evaluate(new_x, 5., new_lam-penalty*g, penalties)
        stationarity = float(np.max(abs(new_x-np.clip(new_x-grad/scale, lower, 1.))))
        complementarity = float(np.max(abs(new_lam*g))/scale)
        violation = metrics["maximum_violation"]
        history.append(dict(beta=5., penalty=penalty, iterations=int(fit.nit), message=str(fit.message),
                            stationarity=stationarity, complementarity=complementarity, **metrics))
        if violation == 0. and (best is None or metrics["volume"] < best[1]["volume"]):
            candidate = dict(data, design=new_x, **metrics)
            try:
                check_data(candidate)
            except (ValueError, RuntimeError) as error:
                history[-1]["reassembly_failure"] = str(error)
            else:
                best = (new_x.copy(), metrics.copy())
        record = dict(seed_identity=identity, design=new_x.tolist(), multipliers=new_lam.tolist(),
                      penalty=penalty, history=history)
        temporary = progress.with_name(progress.name+".tmp")
        temporary.write_text(json.dumps(record, allow_nan=False)+"\n")
        temporary.replace(progress)
        print(json.dumps(history[-1]), flush=True)
        if violation == 0. and max(stationarity, complementarity) <= .01:
            reason = "kkt_tolerance"
            break
        if (np.max(abs(new_x-x)) <= np.finfo(float).eps and
                np.max(abs(new_lam-lam)) <= np.finfo(float).eps*max(1., np.max(abs(lam)))):
            break
        if violation > .25*previous_violation:
            penalty *= 10.
        if penalty > 1e12:
            reason = "penalty_conditioning_limit"
            break
        x, lam = new_x, new_lam
        previous_violation = violation
    if best is None:
        raise ValueError("no independently checked feasible field")
    design, metrics = best
    result = dict(data, design=design.tolist(), **metrics)
    result.update(method="refined_local_augmented_lagrangian", stop_reason=reason,
                  history=history, seed=str(seed), design_minimum=lower,
                  state_precision="extended_residual_refinement")
    output.write_text(json.dumps(result, allow_nan=False)+"\n")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=Path)
    parser.add_argument("--kkt", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    run(args.seed, args.kkt, args.output)

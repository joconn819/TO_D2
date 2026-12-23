#!/usr/bin/env python3
"""Check two-load GCMMA and matched MMA using independent FE and first primal models."""
import argparse
from copy import deepcopy
from collections import Counter
import csv
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.optimize import minimize

from check_heat_case_boundary_flux import reference, read_vtu_density
from check_native_ab import responses
from worst_case_elasticity_2d import filter_matrix

ROOT = Path(__file__).resolve().parents[1]


def variants():
    for physics, modes in (("elasticity", ("weighted_sum", "worst_case", "single")),
                           ("heat", ("weighted_sum", "worst_case"))):
        for mode in modes:
            fixture = "gcmma-" + physics + "-loads-2d"
            case = json.loads((ROOT/f"cases/{fixture}.json").read_text())
            case["load"]["aggregation"] = mode
            if mode == "single":
                case["load"]["objective_case"] = "B"
            for method, steps in (("GCMMA", 1), ("GCMMA", 20), ("MMA", 20)):
                trial = deepcopy(case)
                trial["optimizer"] = method
                trial["optimization"]["iterations"] = steps
                trial["name"] = f"{physics}-{mode}-{method.lower()}-{steps}"
                yield trial
    # A top-level boundary flux previously disappeared during the trial solve.
    case = json.loads((ROOT/"cases/gcmma-heat-loads-2d.json").read_text())
    case["name"] = "heat-default_flux-gcmma-1"
    case["optimization"]["iterations"] = 1
    load = case["load"]
    case["load"] = {k: v for k, v in load["cases"][0].items() if k not in ("name", "weight")}
    case["load"]["sink"] = load["sink"]
    yield case


def independent(case, density):
    if "cases" not in case["load"]:
        return reference.solve(case, density)["thermal_compliance"], {}
    values = {}
    for load in case["load"]["cases"]:
        if case["physics"] == "elasticity":
            value = responses(dict(case, load=load), density)["compliance"]
        else:
            settings = dict(load, sink=case["load"]["sink"])
            if "sink_patch" in load:
                lo, hi = load["sink_patch"]["ranges"]["y"]
                settings["sink"] = dict(center_y=(lo+hi)/2, width_y=hi-lo)
            result = reference.solve(dict(case, load=settings), density)
            if max(result["relative_heat_imbalance"], result["relative_free_residual"]) > 1e-9:
                raise ValueError("independent heat residual failed")
            value = result["thermal_compliance"]
        values[load["name"]] = value
    mode = case["load"]["aggregation"]
    if mode == "single":
        objective = values[case["load"]["objective_case"]]
    elif mode == "worst_case":
        objective = max(values.values())
    else:
        objective = sum(load["weight"]*values[load["name"]] for load in case["load"]["cases"])
    return objective, values


def first_step(case):
    opt = case["optimization"]
    shape = case["mesh"]["ny"], case["mesh"]["nx"]
    n = shape[0]*shape[1]
    if n > 128:
        raise ValueError("independent model limited to 128 cells")
    filt, area = filter_matrix(case)
    x = np.full(n, opt["volume_fraction"])
    volume_gradient = filt.T @ np.full(n, area)
    move = opt["move_limit"]
    distance = .5*(1.-opt.get("minimum_density", .001))

    def objective(z):
        return independent(case, (filt @ z).reshape(shape))[0]

    base = objective(x)
    h = 1e-5
    gradient = np.array([(objective(x+d)-objective(x-d))/(2*h) for d in h*np.eye(n)])
    trials = []
    for attempt in range(21):
        curvature = 10.**(attempt-5)
        p = distance**2*(np.maximum(gradient, 0) + curvature)
        q = distance**2*(np.maximum(-gradient, 0) + curvature)
        scale = max(1., np.max(np.abs(gradient)), curvature)

        def change(dx):
            return p @ (1/(distance-dx)-1/distance) + q @ (1/(distance+dx)-1/distance)

        result = minimize(lambda dx: change(dx)/scale, np.zeros(n), method="SLSQP",
                          bounds=[(-move, move)]*n,
                          jac=lambda dx: (p/(distance-dx)**2 - q/(distance+dx)**2)/scale,
                          constraints=dict(type="ineq", fun=lambda dx: -volume_gradient @ dx,
                                           jac=lambda dx: -volume_gradient),
                          options=dict(maxiter=300, ftol=1e-12))
        if not result.success or volume_gradient @ result.x > 1e-9:
            raise ValueError(f"independent GCMMA model failed {result.message}")
        candidate = x+result.x
        actual = objective(candidate)
        upper = float(base+change(result.x))
        trials.append(dict(curvature=curvature, approximate=upper, actual=actual))
        if upper+1e-10*max(1., abs(actual)) >= actual:
            return (filt @ candidate).reshape(shape), trials
    raise ValueError("reference failed to find a conservative candidate")


def verify(case, folder):
    name = case["name"]
    prefix = folder/name
    opt = case["optimization"]
    iterations = opt["iterations"]
    method = case["optimizer"]
    if json.loads(prefix.with_suffix(".json").read_text()) != case:
        raise ValueError(f"wrong input {name}")
    summary = json.loads(prefix.with_suffix(".optimization.json").read_text())
    grid = read_vtu_density(prefix.with_suffix(".vtu"))
    field = np.array(grid.density)
    fraction = opt["volume_fraction"]
    if summary["iterations"] != iterations or summary["stop_reason"] != "iteration_limit":
        raise ValueError(f"wrong update count {name}")
    if (summary.get("load_case_aggregation") != case["load"].get("aggregation") or
            summary.get("objective_case") != case["load"].get("objective_case")):
        raise ValueError(f"wrong objective selection {name}")
    with prefix.with_suffix(".csv").open() as stream:
        history = list(csv.DictReader(stream))
    if (len(history) != iterations+1 or max(float(r["volume_fraction"]) for r in history) > fraction+1e-8
            or abs(field.mean()-summary["volume_fraction"]) > 1e-6):
        raise ValueError(f"incorrect volume or history {name}")
    with prefix.with_suffix(".linear-solves.csv").open() as stream:
        solves = list(csv.DictReader(stream))
    counts = Counter((int(r["optimization_iteration"]), r["phase"]) for r in solves)
    nloads = len(case["load"].get("cases", [None]))
    if counts.pop((0, "initial_design"), 0) != nloads:
        raise ValueError("incorrect initial load count")
    trials = []
    for i in range(1, iterations+1):
        if counts.pop((i, "updated_design"), 0) != nloads:
            raise ValueError("missing accepted state")
        count = counts.pop((i, "gcmma_conservative_candidate"), 0)
        if count % nloads or not (nloads <= count <= 21*nloads if method == "GCMMA" else count == 0):
            raise ValueError("unexpected number of candidate states")
        trials.append(count//nloads)
    residual = max(float(r["relative_true_residual"]) for r in solves)
    if counts or not residual < 1e-8:
        raise ValueError("unexpected state trace or residual")
    report = dict(candidate_counts=trials, state_solves=len(solves), max_residual=residual,
                  final_volume=summary["volume_fraction"], change=float(history[-1]["max_design_change"]))
    for phase, rho in (("initial", np.full_like(field, fraction)), ("final", field)):
        objective, values = independent(case, rho)
        suffix = "response" if case["physics"] == "heat" else "compliance"
        reported = {r["name"]: r[f"{phase}_{suffix}"] for r in summary.get("load_case_responses", [])}
        if reported.keys() != values.keys():
            raise ValueError("load names differ")
        errors = [abs(reported[k]-v)/max(1., abs(v)) for k, v in values.items()]
        errors.append(abs(summary[phase+"_objective"]-objective)/max(1., abs(objective)))
        if not max(errors) < 2e-6:
            raise ValueError(f"independent response mismatch {name} {phase} {errors}")
        report[phase] = dict(objective=objective, loads=values, max_error=max(errors))
    if iterations == 1:
        predicted, trace = first_step(case)
        gap = float(np.max(np.abs(field-predicted)))
        if not gap < 2e-5 or len(trace) != trials[0]:
            raise ValueError(f"independent GCMMA step mismatch {name}: {gap}, {len(trace)} vs {trials}")
        report.update(first_step_max_error=gap, independent_trials=trace)
    return report


def compare(name, folder, other, report, baseline):
    def read(path):
        with (path/f"{name}.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        metric = "objective" if "objective" in rows[0] else "compliance"
        return np.array([[float(r[k]) for k in (metric, "volume_fraction", "max_design_change")]
                         for r in rows]), np.array(read_vtu_density(path/f"{name}.vtu").density)

    a, x = read(other)
    b, y = read(folder)
    if a.shape != b.shape or x.shape != y.shape or not np.isfinite([*a.flat, *b.flat]).all():
        raise ValueError(f"invalid comparison data {name}")
    error = np.max(np.abs(a-b)/np.maximum(1., np.abs(a)), axis=0)
    density = float(np.max(np.abs(x-y)))
    retries = report["candidate_counts"] == baseline["candidate_counts"]
    return dict(objective_error=error[0], volume_error=error[1], change_error=error[2],
                density_error=density, same_trials=retries,
                passed=bool(retries and density <= 1e-10 and max(error) <= 1e-10))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--run", choices=("serial", "cuda"))
    parser.add_argument("--compare", type=Path, help="also compare with a verified baseline directory")
    args = parser.parse_args()
    out = args.folder
    out.mkdir(exist_ok=True, parents=True)
    reports = {}
    comparison = {}
    if args.compare:
        baseline = json.loads((args.compare/"checks.json").read_text())
    for case in variants():
        name = case["name"]
        print(name, flush=True)
        if args.run:
            path = out/f"{name}.json"
            path.write_text(json.dumps(case, indent=2)+"\n")
            subprocess.run(["/usr/bin/time", "-f", "wall_seconds=%e\npeak_rss_kib=%M\nexit=%x",
                            "-o", out/f"{name}.time", "timeout", "180s", sys.executable,
                            ROOT/"tools/topd2.py", "run", path, "--backend", args.run,
                            "--executable", ROOT/f"build/repo-{args.run}/projection-bin/topd2",
                            "--output-dir", out, "--no-realization"], stdout=subprocess.DEVNULL, check=True)
        reports[name] = verify(case, out)
        subprocess.run([sys.executable, ROOT/"tests/check_case_outputs.py", out/name], check=True)
        if args.compare:
            comparison[name] = compare(name, out, args.compare, reports[name], baseline[name])
    (out/"checks.json").write_text(json.dumps(reports, indent=2, allow_nan=False)+"\n")

    if args.compare:
        (out/"comparison.json").write_text(json.dumps(comparison, indent=2, allow_nan=False)+"\n")
        failed = [name for name, values in comparison.items() if not values["passed"]]
        if failed:
            raise SystemExit(f"cross-backend comparison failed: {failed}")


if __name__ == "__main__":
    main()

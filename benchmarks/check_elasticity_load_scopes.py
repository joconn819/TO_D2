#!/usr/bin/env python3
"""Independent Q1 checks for selectively constrained two-load MMA cantilevers."""
import argparse
from collections import Counter
import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from check_elasticity_multiple_constraints import responses, read_density_vtu
from worst_case_elasticity_2d import filter_matrix


def first_step(case, response_fn=responses, initial_design=None):
    """Difference all responses through the physical filter, then solve the primal MMA model."""
    opt = case["optimization"]
    filt, area = filter_matrix(case)
    shape = (case["mesh"]["ny"], case["mesh"]["nx"])
    n = math.prod(shape)
    if n > 128:
        raise ValueError("finite differences limited to 128 cells")
    x = (np.full(n, opt["volume_fraction"]) if initial_design is None
         else np.asarray(initial_design, dtype=float))
    constraints = case["constraints"]

    def evaluate(design):
        density = (filt @ design).reshape(shape)
        r = response_fn(case, density)
        return np.array([r["compliance"], area * (density.sum() - opt["volume_fraction"] * n),
                         *((r[c["type"]]-c["upper_bound"])/c["scale"] for c in constraints)])

    step = 1e-5
    jac = np.column_stack([(evaluate(x+d) - evaluate(x-d))/(2*step)
                           for d in step*np.eye(n)])
    base = evaluate(x)
    span = 1-opt.get("minimum_density", .001)
    dist = .5*span
    p = np.maximum(jac, 0)*dist**2 + 1e-8*span**2
    q = np.maximum(-jac, 0)*dist**2 + 1e-8*span**2
    scale = max(1., np.max(np.abs(jac[0])))
    p[0] /= scale
    q[0] /= scale

    def model(dx):
        return base + p @ (1/(dist-dx)-1/dist) + q @ (1/(dist+dx)-1/dist)

    def derivative(dx):
        return p/(dist-dx)**2 - q/(dist+dx)**2

    move = opt["move_limit"]
    result = minimize(lambda dx: model(dx)[0], np.zeros(n),
                      jac=lambda dx: derivative(dx)[0], method="SLSQP",
                      bounds=list(zip(np.maximum(-move, opt.get("minimum_density", .001)-x),
                                      np.minimum(move, 1.-x))),
                      constraints=dict(type="ineq", fun=lambda dx: -model(dx)[1:],
                                       jac=lambda dx: -derivative(dx)[1:]),
                      options=dict(ftol=1e-12, maxiter=500))
    if not result.success or np.max(model(result.x)[1:]) > 1e-7:
        raise ValueError(f"first MMA subproblem failed {result.message}, {model(result.x)}")
    return (filt @ (x+result.x)).reshape(shape), model(result.x)[1:].tolist()


def check(case, directory, first=False, violation=False, response_fn=responses):
    prefix = directory/case["name"]
    summary = json.loads(prefix.with_suffix(".optimization.json").read_text())
    density = read_density_vtu(prefix.with_suffix(".vtu"), case)
    loads = case["load"]["cases"]
    entries = {r["type"]: r for r in summary["response_constraints"]}
    if any("independent_state_reanalysis_relative_gap" in v for v in entries.values()):
        raise ValueError("NAND cannot claim an automatic independent reanalysis")
    opt = case["optimization"]
    if opt["change_tolerance"] > 0:
        with prefix.with_suffix(".csv").open() as stream:
            history = list(csv.DictReader(stream))
        if (len(history) != summary["iterations"]+1 or
                summary["iterations"] > opt["iterations"] or
                summary["stop_reason"] != "change_tolerance" or
                float(history[-1]["max_design_change"]) > opt["change_tolerance"] or
                any(float(r["max_design_change"]) <= opt["change_tolerance"] for r in history[1:-1])):
            raise ValueError("incorrect design-change stop")
    elif summary["iterations"] != opt["iterations"]:
        raise ValueError("fixture ended before its fixed update count")
    with prefix.with_suffix(".response-constraints.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != (summary["iterations"]+1)*len(entries):
        raise ValueError("incomplete response history")
    traces = {}
    for kind, entry in entries.items():
        trace = [row for row in rows if row["type"] == kind]
        if [int(r["iteration"]) for r in trace] != list(range(summary["iterations"]+1)):
            raise ValueError("response history iteration mismatch")
        for row in trace:
            residual = (float(row["value"])-entry["upper_bound"])/entry["scale"]
            if not (math.isclose(residual, float(row["normalized_residual"]), abs_tol=1e-13)
                    and float(row["upper_bound"]) == entry["upper_bound"]
                    and float(row["scale"]) == entry["scale"]):
                raise ValueError("response history scaling mismatch")
        if (entry["initial"] != float(trace[0]["value"]) or
                entry["final"] != float(trace[-1]["value"])):
            raise ValueError("history/summary endpoint mismatch")
        traces[kind] = [float(r["normalized_residual"]) for r in trace]
    if (summary["load_case_aggregation"] != case["load"]["aggregation"] or
            summary.get("objective_case") != case["load"].get("objective_case") or
            set(entries) != {c["type"] for c in case["constraints"]}):
        raise ValueError("mismatched objective or constraint set")
    expected_roles = Counter(state_for_compliance=len(loads))
    for c in case["constraints"]:
        entry = entries[c["type"]]
        scope = ("load_case" if "load_case" in c else "load_aggregation")
        if entry[scope] != c.get(scope, "weighted_sum"):
            raise ValueError("incorrect response scope")
        role = ("adjoint_for_displacement_projection" if c["type"].startswith("displacement")
                else "adjoint_for_ks_maximum_von_mises_stress")
        expected_roles[role] += 1 if "load_case" in c else len(loads)
    with prefix.with_suffix(".linear-solves.csv").open() as stream:
        solves = list(csv.DictReader(stream))
    residual = max(float(row["relative_true_residual"]) for row in solves)
    if not residual <= 1e-8 or len(solves) != sum(expected_roles.values())*(summary["iterations"]+1):
        raise ValueError("linear solve diagnostics failed")
    for i in range(summary["iterations"]+1):
        if Counter(row["solve_role"] for row in solves
                   if int(row["optimization_iteration"]) == i) != expected_roles:
            raise ValueError(f"solve count mismatch at iteration {i}")
    gaps = []

    def compare(native, ref):
        error = abs(native-ref)/max(1., abs(ref))
        if not error < 2e-6:
            raise ValueError(f"response mismatch {native} vs {ref}")
        gaps.append(error)

    seed = None
    initial = np.full_like(density, case["optimization"]["volume_fraction"])
    if case["optimization"].get("initial_design_file"):
        seed = json.loads(prefix.with_suffix(".initial-design.json").read_text())
        filt, _ = filter_matrix(case)
        initial = (filt @ np.asarray(seed["values"])).reshape(density.shape)
    phases = {}
    for phase, field in [("initial", initial),
                         ("final", density)]:
        agg = response_fn(case, field)
        compare(summary[f"{phase}_objective"], agg["compliance"])
        per_load = {}
        for load, native in zip(loads, summary["load_case_responses"], strict=True):
            if native["name"] != load["name"]:
                raise ValueError("load name mismatch")
            ref = response_fn(dict(case, load=load), field)
            compare(native[f"{phase}_compliance"], ref["compliance"])
            for c in case["constraints"]:
                suffix = "ks_stress" if c["type"].startswith("ks_") else "displacement"
                key = f"{phase}_{suffix}"
                if c.get("load_case", load["name"]) == load["name"]:
                    compare(native[key], ref[c["type"]])
                elif key in native:
                    raise ValueError(f"unexpected adjoint response for {load['name']}")
            per_load[load["name"]] = ref
        for kind, entry in entries.items():
            compare(entry[phase], agg[kind])
        phases[phase] = dict(aggregate=agg, isolated=per_load)
    residuals = {}
    for c in case["constraints"]:
        kind = c["type"]
        residual = (phases["final"]["aggregate"][kind]-c["upper_bound"])/c["scale"]
        compare(entries[kind]["normalized_final_residual"], residual)
        residuals[kind] = residual
    compare(summary["volume_fraction"], float(density.mean()))
    residuals["volume"] = float(density.mean())-case["optimization"]["volume_fraction"]
    report = dict(phases=phases, max_relative_error=max(gaps), residuals=residuals,
                  positive_residual_counts={k: sum(v > 1e-5 for v in trace)
                                            for k, trace in traces.items()},
                  solves=len(solves), iterations=summary["iterations"])
    if first:
        if summary["iterations"] != 1:
            raise ValueError("first step check requires a single update")
        expected, model_residuals = first_step(case, response_fn, seed["values"] if seed else None)
        report.update(field_error=float(np.max(np.abs(expected-density))),
                      model_residuals=model_residuals)
        if report["field_error"] > 2e-5:
            raise ValueError(f"first MMA update mismatch {report['field_error']}")
    elif violation:
        if not residuals["ks_maximum_von_mises_stress"] > 1e-5:
            raise ValueError("expected the adverse stress control to violate the final bound")
    elif max(residuals.values()) > 1e-5:
        raise ValueError(f"infeasible final design {residuals}")
    return report


def sweep(directory):
    from run_elasticity_load_scopes import variants
    reports, fields = {}, {}
    for case, mode in variants():
        name = case["name"]
        if json.loads((directory/f"{name}.json").read_text()) != case:
            raise ValueError(f"{name} fixture mismatch")
        if mode == "reject":
            message = (directory/f"{name}.txt").read_text().strip()
            if ("infeasible within move bounds" not in message or
                    (directory/f"{name}.optimization.json").exists()):
                raise ValueError("unexpected move infeasibility record")
            reports[name] = dict(rejected=message)
            continue
        reports[name] = check(case, directory, mode == "first", mode == "violation")
        fields[name] = read_density_vtu(directory/f"{name}.vtu", case)
    for key, control in [("reordered-worst", "active-worst"), ("reweighted-named", "active-named")]:
        gap = float(np.max(np.abs(fields[key]-fields[control])))
        if gap > 1e-7:
            raise ValueError(f"{key} selection changed")
        reports[key]["control_density_max_difference"] = gap
    if max(abs(r) for r in reports["active-worst"]["model_residuals"]) > 1e-7:
        raise ValueError("first-step check must exercise all three inequalities")
    return reports


def compare(serial, cuda, fixtures=None):
    """Measure backend differences separately from response and feasibility gates."""
    from run_elasticity_load_scopes import variants

    def history(prefix, suffix):
        with prefix.with_suffix(suffix).open() as stream:
            return list(csv.DictReader(stream))

    report = {}
    for case, mode in (fixtures or variants)():
        if mode == "reject":
            continue
        paths = [directory/case["name"] for directory in (serial, cuda)]
        gaps = {}
        for suffix, columns in [(".csv", ["compliance", "volume_fraction", "max_design_change"]),
                                (".response-constraints.csv", ["value", "normalized_residual"])]:
            a, b = (history(p, suffix) for p in paths)
            if [(r["iteration"], r.get("type")) for r in a] != [
                    (r["iteration"], r.get("type")) for r in b]:
                raise ValueError("unmatched backend histories")
            for key in columns:
                gaps[key] = max(abs(float(x[key])-float(y[key]))/max(1., abs(float(x[key])))
                                for x, y in zip(a, b))
        a, b = (read_density_vtu(p.with_suffix(".vtu"), case) for p in paths)
        gaps["density_max_difference"] = float(np.max(np.abs(a-b)))
        report[case["name"]] = gaps
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--case", type=Path)
    parser.add_argument("--first", action="store_true")
    parser.add_argument("--compare", type=Path)
    args = parser.parse_args()
    if args.compare:
        output = compare(args.directory, args.compare)
    elif args.case:
        output = check(json.loads(args.case.read_text()), args.directory, args.first)
    else:
        output = sweep(args.directory)
    print(json.dumps(output, indent=2))

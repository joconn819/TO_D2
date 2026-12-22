#!/usr/bin/env python3
"""Replay independent A/B constraints on exported plane-strain Q1 densities."""
import argparse
import csv
from copy import deepcopy
import json
from pathlib import Path
import sys

import numpy as np

from check_elasticity_load_scopes import check, compare, read_density_vtu

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tests"))
from check_elasticity_ab_supports import independent_responses

STRESS = "ks_maximum_von_mises_stress"
DISPLACEMENT = "displacement_magnitude"


def responses(case, density, stress_samples=None):
    mesh, opt = case["mesh"], case["optimization"]
    if mesh["nx"]*mesh["ny"] > 128:
        raise ValueError("dense independent check limited to 128 cells")
    load = case["load"]
    loads = load.get("cases") or [load]
    objective = load.get("objective_case") or load["name"]
    specs = []
    kinds = []
    for c in case["constraints"]:
        if c["load_case"] not in [item["name"] for item in loads]:
            continue
        kinds.append(c["type"])
        if c["type"] == STRESS:
            specs.append(dict(case=c["load_case"], response="ks_von_mises",
                              region=c["region"], scale=1., beta=c["ks_parameter"],
                              sampling=c["sampling"]))
        elif c["type"] == DISPLACEMENT:
            specs.append(dict(case=c["load_case"], response=DISPLACEMENT,
                              point=[c["point"]["x"]*mesh["width"], c["point"]["y"]*mesh["height"]]))
        else:
            raise ValueError("unsupported A/B response")
    model = dict(mesh=mesh, material=dict(young=case["material"]["young_modulus"],
                 poisson=case["material"]["poisson_ratio"], minimum_ratio=.001, penalty=3.),
                 cases=loads, objective=dict(case=objective), constraints=specs)
    values = independent_responses(model, density, filtered=True, stress_samples=stress_samples)
    return dict(zip(["compliance", *kinds], map(float, values), strict=True))


def variants():
    base = json.loads((ROOT/"cases/elasticity-native-ab-2d.json").read_text())
    short = deepcopy(base)
    short["name"] = "ab-first"
    short["optimization"]["iterations"] = 1
    yield short, "first"
    reordered = deepcopy(short)
    reordered["name"] = "ab-reordered"
    reordered["load"]["cases"].reverse()
    reordered["constraints"].reverse()
    yield reordered, "first"
    changed = deepcopy(short)
    changed["name"] = "ab-changed-support"
    changed["load"]["cases"][1]["support"] = "right"
    yield changed, "first"
    active = deepcopy(short)
    active["name"] = "ab-active"
    active["constraints"][0].update(upper_bound=27., scale=27.)
    active["constraints"][1].update(upper_bound=1.94, scale=1.94)
    yield active, "first"
    angled = deepcopy(short)
    angled["name"] = "ab-clipped"
    angled["load"]["cases"][1]["traction"].update(range=[.11, .61], vector=[1., -.2])
    yield angled, "first"
    gauss = deepcopy(short)
    gauss["name"] = "ab-quadrature"
    gauss["constraints"][1].update(sampling="state_solver_quadrature_points",
                                   upper_bound=2.6, scale=2.6)
    yield gauss, "first"
    stop = deepcopy(base)
    stop["name"] = "ab-stop"
    stop["optimization"].update(iterations=200, change_tolerance=.01)
    yield stop, "run"
    yield base, "run"
    for factor in (1, 2):
        adverse = deepcopy(base)
        adverse["name"] = f"ab-gauss-original-{factor}"
        adverse["constraints"][1]["sampling"] = "state_solver_quadrature_points"
        adverse["mesh"]["nx"] *= factor
        adverse["mesh"]["ny"] *= factor
        yield adverse, "reject"


def replay(case, field):
    """Hold the exported cellwise density fixed on both meshes. Never refilter it."""
    report = []
    for refinement in (1, 2):
        for sampling in ("cell_centers", "state_solver_quadrature_points"):
            query = deepcopy(case)
            query["mesh"]["nx"] *= refinement
            query["mesh"]["ny"] *= refinement
            spec = next(c for c in query["constraints"] if c["type"] == STRESS)
            spec["sampling"] = sampling
            stresses = []
            values = responses(query, field.repeat(refinement, 0).repeat(refinement, 1), stresses)
            if len(stresses) != 8*refinement**2*(1 if sampling == "cell_centers" else 4):
                raise ValueError("incorrect regional sample count")
            report.append(dict(refinement=refinement, sampling=sampling, count=len(stresses),
                               sample_maximum=max(stresses), **values))
    return report


def verify(directory):
    reports, fields = {}, {}
    for case, mode in variants():
        name = case["name"]
        if json.loads((directory/f"{name}.json").read_text()) != case:
            raise ValueError("A/B fixture changed")
        if mode == "reject":
            message = (directory/f"{name}.txt").read_text().strip()
            if ("infeasible within move bounds" not in message or
                    (directory/f"{name}.optimization.json").exists()):
                raise ValueError("expected rejection of quadrature move")
            reports[name] = dict(rejected=message)
            continue
        reports[name] = check(case, directory, mode == "first", response_fn=responses)
        fields[name] = read_density_vtu(directory/f"{name}.vtu", case)
        summary = json.loads((directory/f"{name}.optimization.json").read_text())
        with (directory/f"{name}.response-constraints.csv").open() as stream:
            histories = list(csv.DictReader(stream))
        reports[name]["peak_residual"] = {
            kind: max(float(row["normalized_residual"]) for row in histories if row["type"] == kind)
            for kind in (DISPLACEMENT, STRESS)}
        stress = next(c for c in summary["response_constraints"] if c["type"] == STRESS)
        spec = next(c for c in case["constraints"] if c["type"] == STRESS)
        if stress["region"] != spec["region"] or stress["sampling"] != spec["sampling"]:
            raise ValueError("regional sampling metadata mismatch")
        if mode == "run":
            reports[name]["sample_checks"] = replay(case, fields[name])
    a, b = [reports[name]["phases"]["initial"]["aggregate"]
            for name in ("ab-first", "ab-changed-support")]
    if any(a[key] != b[key] for key in ("compliance", STRESS)) or a[DISPLACEMENT] == b[DISPLACEMENT]:
        raise ValueError("B support isolation failed")
    gap = float(np.max(np.abs(fields["ab-first"]-fields["ab-reordered"])))
    if gap > 1e-7:
        raise ValueError("A/B reordering changed design")
    reports["ab-reordered"]["density_gap"] = gap
    if max(map(abs, reports["ab-active"]["model_residuals"])) > 1e-7:
        raise ValueError("expected three active inequalities in first model")
    return reports


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--run", choices=("serial", "cuda"))
    parser.add_argument("--compare", type=Path)
    args = parser.parse_args()
    if args.compare:
        print(json.dumps(compare(args.directory, args.compare, variants), indent=2))
        sys.exit(0)
    if args.run:
        from run_elasticity_load_scopes import run
        run(args.directory, args.run, ROOT/f"build/repo-{args.run}/projection-bin/topd2", variants)
    report = verify(args.directory)
    (args.directory/"checks.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(json.dumps({name: row.get("residuals", row.get("rejected")) for name, row in report.items()}))

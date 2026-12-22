#!/usr/bin/env python3
"""Check independent responses, adjoint reuse and matched MMA histories."""
import argparse
import json
from pathlib import Path

import numpy as np

from check_displacement_backends import read
from displacement_constraint_reference import _read_density_vtu, solve_q1_cantilever
from displacement_q2_reference import solve as solve_q2
from run_displacement_matrix_free import FIXTURES, variants


def independent(case, density, degree):
    if degree == 2:
        value, gradient, residual = solve_q2(case, density)
        direction = np.random.default_rng(7).normal(size=density.shape)
        direction /= np.linalg.norm(direction)
        step = 1e-5
        diff = (solve_q2(case, density+step*direction)[0] -
                solve_q2(case, density-step*direction)[0])/(2*step)
        error = abs(diff - (gradient*direction).sum())/max(1., abs(diff))
        if not error <= 1e-6:
            raise ValueError(f"Q2 reference derivative failed with error {error}")
        return value, residual, float(error)
    spec = (case["constraints"][0] if case.get("constraints") else
            case["response"].get("projection") or case["response"]["magnitude"])
    constraint = dict(spec, direction=spec.get("direction", [1, 0]))
    ref = solve_q1_cantilever(dict(case, constraints=[constraint]), density, load_mode="exact_patch")
    value = (ref["displacement_projection"] if "direction" in spec else
             float(np.linalg.norm(ref["point_displacement"])))
    return value, max(ref["relative_free_residual"], ref["relative_vertical_force_imbalance"]), None


def check(directory, role, degree, op, backend, solver):
    name = f"{role}-q{degree}-{op}-{solver}-{backend}"
    control = f"{role}-q{degree}-assembled-CGJacobi-serial"
    case = json.loads((directory/f"{name}.json").read_text())
    summary, history, solves = read(directory, name)
    _, baseline, _ = read(directory, control)
    n = case["optimization"]["iterations"]+1
    if len(history) != n or len(baseline) != n or len(solves) != 2*n:
        raise ValueError(f"{name} missing evaluations")
    for i, row in enumerate(solves):
        if (int(row["optimization_iteration"]) != i//2 or
                not row["solve_role"].startswith("adjoint" if i%2 else "state") or
                not 0 <= float(row["relative_true_residual"]) <= 1.05e-10):
            raise ValueError(f"{name} solve failed {row}")
        if (op in ("matrix_free_cpu", "matrix_free") and i%2 and
                float(row["preconditioner_setup_seconds"]) != 0):
            raise ValueError(f"{name} adjoint setup repeated")
    keys = ["objective" if "objective" in history[0] else "compliance", "volume_fraction",
            "displacement_magnitude" if "displacement_magnitude" in history[0] else "displacement_projection",
            "max_design_change"]
    gaps = {k: max(abs(float(a[k])-float(b[k]))/max(1., abs(float(b[k])))
                   for a, b in zip(history, baseline)) for k in keys}
    nx, ny = case["mesh"]["nx"], case["mesh"]["ny"]
    rho = _read_density_vtu(directory/f"{name}.vtu", nx, ny)
    field_error = float(np.max(np.abs(rho - _read_density_vtu(directory/f"{control}.vtu", nx, ny))))
    if not (field_error <= 2e-6 and max(gaps.values()) <= 2e-6):
        raise ValueError(f"{name} history or density mismatch {gaps}, {field_error}")
    entry = (summary["response_constraints"][0] if case.get("constraints") else
             summary["objective_response"])
    phases = {}
    for phase, field in (("initial", np.full_like(rho, case["optimization"]["volume_fraction"])),
                         ("final", rho)):
        value, residual, directional_error = independent(case, field, degree)
        error = abs(entry[phase]-value)/max(1., abs(value))
        if not (error <= 2e-6 and residual <= 1e-8):
            raise ValueError(f"{name} {phase} independent check failed {error}, {residual}")
        phases[phase] = dict(reference=value, relative_error=error, residual=residual,
                             reference_directional_error=directional_error)
    if "upper_bound" in entry and phases["final"]["reference"] > entry["upper_bound"]+1e-5:
        raise ValueError(f"{name} infeasible final bound")
    return dict(case=name, history_gaps=gaps, field_error=field_error, phases=phases,
                max_residual=max(float(r["relative_true_residual"]) for r in solves),
                solves=len(solves), total_iterations=sum(int(r["iterations"]) for r in solves))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--backend", choices=["serial", "cuda"])
    args = parser.parse_args()
    print(json.dumps([check(args.directory, role, *variant) for role in FIXTURES
                      for variant in variants() if args.backend in (None, variant[2])], indent=2))

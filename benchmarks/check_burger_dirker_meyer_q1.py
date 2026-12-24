#!/usr/bin/env python3
"""Compare fixed Burger–Dirker–Meyer fields using independent FV and Q1 solves."""

import argparse
import json
from pathlib import Path

import numpy as np

from burger_dirker_meyer_heat_fvm import Cube
from heat_volume_to_sink_3d_reference import solve

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true", help="include a 60³ fixed-field check")
    args = parser.parse_args()
    archive = ROOT / "docs/assets/data/burger-dirker-meyer-20261224"
    record = json.loads((archive / "mma-grid-20.json").read_text())
    case = {
        "mesh": dict(nx=20, ny=20, nz=20, width=1., height=1., depth=1.),
        "material": {"thermal_conductivity": 500.},
        "load": {"heat_source": 1., "sink_patch_3d": {
            "face": "x_min", "ranges": {"y": [.45, .55], "z": [.45, .55]}}},
        "optimization": {"minimum_conductivity_ratio": 1/500, "penalty": 3.},
        "constraints": [{"type": "mean_temperature", "upper_bound": 0., "scale": 1.,
                         "region": {"name": "domain", **{
                             a+suffix: value for a in "xyz"
                             for suffix, value in (("_min", 0.), ("_max", 1.))}}}],
    }
    problem = Cube(20)
    results = {}
    # A full-face manufactured case checks both discretizations and scaling.
    full = dict(case, mesh=dict(case["mesh"], nx=10, ny=10, nz=10),
                load={"heat_source": 1., "sink_patch_3d": {
                    "face": "x_min", "ranges": {"y": [0., 1.], "z": [0., 1.]}}})
    zero = np.zeros((10,)*3)
    q1_full = solve(full, zero, cell_sources=np.ones_like(zero))["mean_temperature"]
    fv_full = Cube(10, sink_width=1.).evaluate(zero.ravel(), 3.)[0]
    assert abs(q1_full-(1/3-1/1200)) < 1e-9
    assert abs(fv_full-(1/3+1/600)) < 1e-9
    results["full_face_analytic"] = dict(q1_mean=q1_full, fvm_mean=fv_full)
    for name, theta in (("uniform", np.full(8000, .1)),
                        ("mma_final", np.asarray(record["final_density"]))):
        mean, _, fv = problem.evaluate(theta, 3., include_state=True)
        density = theta.reshape((20,)*3)
        q1 = solve(case, density, cell_sources=1-density**3)
        assert abs(fv["generated_heat"]-q1["total_heat_input"]) < 1e-10
        assert q1["relative_heat_imbalance"] < 1e-9
        assert q1["relative_free_residual"] < 1e-9
        results[name] = dict(fvm_mean=mean, q1_mean=q1["mean_temperature"],
                             relative_mean_gap=abs(mean-q1["mean_temperature"]) /
                             q1["mean_temperature"],
                             generated_heat=fv["generated_heat"],
                             q1_balance=q1["relative_heat_imbalance"],
                             fvm_balance=fv["relative_balance"])
    for n in ((40, 60, 80) if args.extended else (40,)):
        density = np.full((n,)*3, .1)
        mean, _, fv = Cube(n).evaluate(density.ravel(), 3.)
        fine_case = dict(case, mesh=dict(case["mesh"], nx=n, ny=n, nz=n))
        q1 = solve(fine_case, density, cell_sources=1-density**3,
                   linear_solver="cg_jacobi")
        assert abs(fv["generated_heat"]-q1["total_heat_input"]) < 1e-10
        assert q1["relative_heat_imbalance"] < 1e-9
        assert q1["relative_free_residual"] < 1e-9
        results[f"uniform_{n}"] = dict(fvm_mean=mean, q1_mean=q1["mean_temperature"],
            relative_mean_gap=abs(mean-q1["mean_temperature"])/q1["mean_temperature"],
            generated_heat=fv["generated_heat"], q1_balance=q1["relative_heat_imbalance"],
            fvm_balance=fv["relative_balance"])
    if args.extended:
        inverse_n = 1/np.array([40., 60., 80.])
        fits = {}
        for method in ("fvm_mean", "q1_mean"):
            values = np.array([results[f"uniform_{n}"][method] for n in (40, 60, 80)])
            slope, intercept = np.polyfit(inverse_n, values, 1)
            fits[method] = dict(extrapolated=float(intercept),
                maximum_fit_residual=float(np.max(abs(slope*inverse_n+intercept-values))))
        results["linear_h_extrapolation"] = fits
    name = "q1-comparison-extended.json" if args.extended else "q1-comparison.json"
    (archive / name).write_text(json.dumps(results, indent=2) + "\n")
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()

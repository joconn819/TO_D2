#!/usr/bin/env python3
"""Independently reanalyze saved projected-gradient designs and frozen stationarity."""
import argparse
import json
from pathlib import Path
import tempfile

import numpy as np

from adaptive_optimized_ladder import native
from adaptive_projected_lbfgs import project
from patch_indicator_reference import assemble


def check(executable, results, directory):
    audit = {}
    for name, result in results.items():
        dim, elastic = result["dimension"], result["physics"] == "elasticity"
        n = 4 if dim == 3 else 8
        nx, ny = (2*n, n) if elastic and dim == 2 else (n, n)
        shape = (n, ny, nx) if dim == 3 else (ny, nx)
        mesh = dict(nx=nx, ny=ny, width=2. if elastic else 1., height=1.,
                    roles=[0]*int(np.prod(shape)), filter_radius=.38)
        if dim == 3:
            mesh.update(nz=n, depth=1.)
        material = (dict(young_modulus=1., void_modulus=.001, poisson_ratio=.3,
                         vertical_traction=-1.) if elastic else
                    dict(conductivity=1., void_conductivity=.001, source=1.))
        request = dict(mesh, **material, design=result["design"])
        fixed = native(executable, dict(request, policy="fixed_patch",
                                        fixed_parents=result["final_parents"]),
                       result["physics"], directory)
        uniform = native(executable, dict(request, policy="uniform"), result["physics"], directory)
        x = np.asarray(result["design"])
        g = np.asarray(fixed["gradient"])/result["initial_compliance"]
        residual = float(np.max(np.abs(x-project(x-g, fixed["volume_gradient"], .4))))
        uniform_gradient = np.asarray(uniform["gradient"])/result["initial_compliance"]
        uniform_residual = float(np.max(np.abs(
            x-project(x-uniform_gradient, uniform["volume_gradient"], .4))))
        gradient_gap = float(np.max(np.abs(g-uniform_gradient)) /
                             max(1e-30, np.max(np.abs(uniform_gradient))))
        rho = np.asarray(uniform["physical_density"]).reshape(shape)
        coefficient = .001+.999*rho**3
        for axis in range(dim):
            coefficient = coefficient.repeat(2, axis=axis)
        reference = assemble(coefficient, elastic, [mesh["width"], 1.]+([1.] if dim == 3 else []),
                             -1. if elastic else 1.)
        compliance = float(reference["rhs"] @ reference["u"])
        gap = abs(compliance-uniform["compliance"])/max(1., abs(compliance))
        if (gap > 2e-7 or abs(fixed["volume"]-.4) > 1e-8 or
                abs(fixed["compliance"]-result["final_compliance"]) > 1e-8*max(1., fixed["compliance"])):
            raise ValueError(f"{name} final reanalysis mismatch")
        if result["stop_reason"] == "frozen_stationary" and residual > 1e-4:
            raise ValueError(f"{name} stationarity gate failed")
        values = [r["compliance"] for r in result["history"]] + [fixed["compliance"]]
        if any(b > a*(1+1e-10) for a, b in zip(values, values[1:])):
            raise ValueError(f"{name} objective increased")
        audit[name] = dict(frozen_compliance=fixed["compliance"], volume=fixed["volume"],
                           projected_residual=residual, uniform_compliance=compliance,
                           uniform_projected_residual=uniform_residual,
                           relative_uniform_gradient_error=gradient_gap,
                           uniform_relative_gap=gap, stop_reason=result["stop_reason"])
    return audit


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temporary:
        audit = check(args.executable.resolve(), json.loads(args.results.read_text()), Path(temporary))
    args.output.write_text(json.dumps(audit, indent=2, allow_nan=False)+"\n")

#!/usr/bin/env python3
"""Audit uniform-reference responses and directional derivatives of the screen."""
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
        x = np.asarray(result["design"])
        direction = np.cos(1.7*np.arange(x.size))
        direction[(x < .0011) | (x > .9999)] = 0.
        if not np.any(direction):
            raise ValueError("no interior derivative probe")
        def evaluate(design):
            return native(executable, dict(mesh, **material, design=design.tolist(), policy="uniform"),
                          result["physics"], directory)
        def independent(response):
            rho = np.asarray(response["physical_density"]).reshape(shape)
            coefficient = .001+.999*rho**3
            for axis in range(dim):
                coefficient = coefficient.repeat(2, axis=axis)
            state = assemble(coefficient, elastic, [mesh["width"], 1.]+([1.] if dim == 3 else []),
                             -1. if elastic else 1.)
            return float(state["rhs"] @ state["u"])
        uniform = evaluate(x)
        value = independent(uniform)
        h = 1e-5
        fd = (independent(evaluate(x+h*direction))-independent(evaluate(x-h*direction)))/(2*h)
        analytic = float(np.asarray(uniform["gradient"]) @ direction)
        derivative_gap = abs(fd-analytic)/max(1., abs(fd), abs(analytic))
        residual = float(np.max(abs(x-project(x-np.asarray(uniform["gradient"])/result["initial_compliance"],
                                              uniform["volume_gradient"], .4))))
        gap = abs(value-result["uniform_compliance"])/max(1., abs(value))
        if (gap > 2e-7 or derivative_gap > 2e-5 or abs(uniform["volume"]-.4) > 1e-8 or
                abs(residual-result["uniform_projected_residual"]) > 1e-9 or
                result["evaluations"] > 240 or
                (result["stop_reason"] == "uniform_stationary" and residual > 1e-4+1e-10)):
            raise ValueError(f"{name} uniform audit failed")
        audit[name] = dict(uniform_compliance=value, relative_response_gap=gap,
                           directional_relative_gap=derivative_gap, projected_residual=residual,
                           stop_reason=result["stop_reason"], evaluations=result["evaluations"])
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

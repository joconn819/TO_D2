#!/usr/bin/env python3
"""Independently reassemble saved projected RAMP pilot designs."""
import argparse
import json
from pathlib import Path

import numpy as np

from patch_indicator_reference import assemble
from projected_ramp_oc import heaviside
from worst_case_elasticity_2d import filter_matrix


def check(results):
    audit = {}
    for name, result in results.items():
        elastic = name.startswith("elasticity-")
        nx, ny = (32, 16) if elastic else (16, 16)
        width = 2. if elastic else 1.
        filt, _ = filter_matrix(dict(mesh=dict(nx=nx, ny=ny, width=width, height=1.),
                                      optimization=dict(filter_radius=.075)))
        x = np.asarray(result["design"])
        if x.size != nx*ny or np.any(x < .001-1e-12) or np.any(x > 1.+1e-12):
            raise ValueError("invalid saved design")
        z = filt @ x
        rho = heaviside(z, .6)[0]
        coefficient = (.001+.999*rho/(1+2.4*(1-rho))).reshape(ny, nx)
        refined = coefficient.repeat(2, axis=0).repeat(2, axis=1)
        ref = assemble(refined, elastic, [width, 1.], -1. if elastic else 1.)
        compliance = float(ref["rhs"] @ ref["u"])
        gap = abs(compliance-result["history"][-1]["compliance"])/max(1., abs(compliance))
        volume = float(heaviside(z, .4)[0].mean())
        if gap > 2e-7 or abs(volume-.4) > 1e-8:
            raise ValueError(f"{name} independent reanalysis failed")
        history = result["history"]
        if "line-search" in name:
            if any(b["compliance"] > a["compliance"]+1e-10 for a, b in zip(history, history[1:])):
                raise ValueError(f"{name} line search increased objective")
            if result["stop_reason"] == "change_and_stationarity" and (
                    history[-2]["max_change"] > .01+1e-12 or history[-1]["projected_residual"] > .01):
                raise ValueError(f"{name} stop gate failed")
        audit[name] = dict(compliance=compliance, relative_gap=gap, volume=volume,
                           stop_reason=result["stop_reason"])
    return audit


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(check(json.loads(args.results.read_text())), indent=2, allow_nan=False)+"\n")

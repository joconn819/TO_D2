#!/usr/bin/env python3
"""Check filter conventions against the source's uniform physical initialization."""
import argparse
import json
from pathlib import Path

import numpy as np

from rutsch_volume_al_pilot import Pilot


def check(n):
    result = {}
    for padding in ("active", "zero_exterior"):
        pilot = Pilot(n, 0., padding)
        filtered = pilot.filter @ np.ones(pilot.ns)
        projections = {}
        for beta in (.1, 5.):
            rho = 1e-9+(1.-1e-9)*(np.tanh(beta/2)+np.tanh(beta*(filtered-.5)))/(2*np.tanh(beta/2))
            projections[str(beta)] = dict(minimum=float(rho.min()), maximum=float(rho.max()),
                                           mean=float(rho.mean()))
        result[padding] = dict(filter_row_sum_min=float(filtered.min()),
                               filter_row_sum_max=float(filtered.max()),
                               projected_density=projections)
        del pilot
    if abs(result["active"]["projected_density"]["0.1"]["minimum"]-1.) > 1e-12:
        raise ValueError("active normalization does not preserve uniform density")
    if result["zero_exterior"]["projected_density"]["0.1"]["minimum"] >= 1.-1e-6:
        raise ValueError("expected boundary reduction with zero exterior")
    return dict(grid=n, conventions=result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps([check(n) for n in (80, 200)], indent=2)+"\n")

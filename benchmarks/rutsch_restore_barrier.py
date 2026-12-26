"""Restore a penalized source design toward solid and verify exact stiffness."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from l_bracket_stress_reference import von_mises
from rutsch_refined_state import factor_state, refine
from rutsch_volume_al_pilot import Pilot


def restore(progress, output, solid_fraction):
    data = json.loads(progress.read_text())
    if not 0. <= solid_fraction <= 1.:
        raise ValueError("solid fraction must be between zero and one")
    pilot = Pilot(200, 0., "active")
    model = pilot.model
    if data["load_pad_exclusion"]:
        centers = (model.origins+.5)/200
        pilot.stress_cells &= ~((centers[:, 0] >= .8) & (centers[:, 1] >= .2) &
                               (centers[:, 1] <= .4))
    x = np.asarray(data["design"], dtype=float)
    if x.shape != (pilot.ns,) or np.any(~np.isfinite(x)) or np.any(x < 1e-9) or np.any(x > 1.):
        raise ValueError("invalid continuation design")
    x = x+solid_fraction*(1.-x)
    rho, _ = pilot.project(pilot.filter @ x+pilot.filter_offset, 5.)
    matrix, factor = factor_state(pilot, rho)
    state = np.zeros(model.size, dtype=np.longdouble)
    state[model.free] = refine(matrix, factor, model.force[model.free])
    stress = np.einsum("ab,bi,ci->ca", pilot.constitutive, pilot.center, state[model.dofs])
    vm, _ = von_mises(stress)
    utilization = float((rho/(.2+.8*rho)*vm/pilot.stress_limit)[pilot.stress_cells].max())
    displacement = float((-state[pilot.nodes]/pilot.displacement_limit).max())
    metrics = dict(volume=float(rho.mean()), stress_utilization=utilization,
                   displacement_utilization=displacement,
                   maximum_violation=max(0., utilization-1., displacement-1.))
    if metrics["maximum_violation"] > 0.:
        raise ValueError(f"restored field is infeasible: {metrics}")
    record = dict(grid=[200, 200], stiffness_floor=0., padding="active",
                  stress_exclusion="load_square_0.2" if data["load_pad_exclusion"] else "edge_band",
                  stress_limit=pilot.stress_limit, displacement_limit=pilot.displacement_limit,
                  method="solid_fraction_feasibility_restoration",
                  state_precision="extended_residual_refinement",
                  source_sha256=hashlib.sha256(progress.read_bytes()).hexdigest(),
                  solid_fraction=solid_fraction, stop_reason="feasible_restoration",
                  history=[dict(beta=5., **metrics)], design=x.tolist(), **metrics)
    output.write_text(json.dumps(record, allow_nan=False)+"\n")
    return metrics


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("progress", type=Path)
    parser.add_argument("--solid-fraction", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(restore(args.progress, args.output, args.solid_fraction)))

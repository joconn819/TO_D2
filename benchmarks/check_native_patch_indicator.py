#!/usr/bin/env python3
"""Compare native adaptive-patch selection with independent nested Q1 assembly."""
import argparse
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from patch_indicator_reference import assess

ROOT = Path(__file__).resolve().parents[1]


def run(executable):
    rng = np.random.default_rng(20261224)
    results = {}
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)/"request.json"
        for physics in ("heat", "elasticity"):
            for dim in (2, 3):
                suffix = "-3d" if dim == 3 else ""
                case = json.loads((ROOT/f"cases/local-{physics}-adaptive{suffix}.json").read_text())
                mesh, material = case["mesh"], case["material"]
                mesh.update(nx=8 if dim == 2 else 6, ny=8 if dim == 2 else 6)
                if dim == 3:
                    mesh["nz"] = 6
                shape = tuple(mesh[k] for k in (("ny", "nx") if dim == 2 else ("nz", "ny", "nx")))
                mesh["roles"] = [0]*int(np.prod(shape))
                design = rng.uniform(.15, .85, shape)
                load = case["load"]["source" if physics == "heat" else "vertical_traction"]
                request = dict(mesh, **material, design=design.ravel().tolist(),
                               filter_radius=case["optimization"]["filter_radius"])
                request["source" if physics == "heat" else "vertical_traction"] = load
                option = f"--local-{physics}-transfer" + ("-3d" if dim == 3 else "")
                def native(policy):
                    path.write_text(json.dumps(dict(request, policy=policy)))
                    return json.loads(subprocess.check_output([str(executable), option, str(path)], text=True))
                coarse, adaptive = native("coarse"), native("adaptive_patch")
                rho = np.array(coarse["physical_density"]).reshape(shape)
                high, low = ((material["conductivity"], material["void_conductivity"]) if physics == "heat"
                             else (material["young_modulus"], material["void_modulus"]))
                coef = low+(high-low)*rho**3
                lengths = [mesh[k] for k in (("width", "height") if dim == 2 else ("width", "height", "depth"))]
                reference, scores = assess(coef, physics == "elasticity", lengths, load, True)
                gap = abs(coarse["compliance"]-reference["coarse_compliance"])/abs(reference["coarse_compliance"])
                selected = adaptive["selected_parents"]
                count = max(1, (rho.size+(3 if dim == 2 else 7))//(4 if dim == 2 else 8))
                expected = np.argsort(-scores.ravel(), kind="stable")[:count]
                ranking_gap = abs(scores.ravel()[selected].sum()-scores.ravel()[expected].sum())
                if (gap > 1e-8 or len(selected) != count or len(set(selected)) != count or
                        ranking_gap > max(1e-12, 1e-7*scores.sum())):
                    raise ValueError(f"{physics} {dim}D native mismatch: {gap}, {ranking_gap}")
                # The derivative is valid locally while the selected mesh stays fixed.
                direction = np.cos(np.arange(design.size)*.37).reshape(shape)
                epsilon = 1e-6
                values = []
                for sign in (1, -1):
                    request["design"] = (design+sign*epsilon*direction).ravel().tolist()
                    perturbed = native("adaptive_patch")
                    if set(perturbed["selected_parents"]) != set(selected):
                        raise ValueError(f"{physics} {dim}D patch selection changed during derivative check")
                    values.append(perturbed["compliance"])
                fd = (values[0]-values[1])/(2*epsilon)
                analytic = float(np.array(adaptive["gradient"]) @ direction.ravel())
                derivative_gap = abs(fd-analytic)/max(abs(fd), 1e-10)
                if derivative_gap > 2e-5:
                    raise ValueError(f"{physics} {dim}D gradient mismatch: {derivative_gap}")
                results[f"{physics}_{dim}d"] = dict(coarse_relative_gap=gap,
                    selected_score_gap=ranking_gap, selected=selected,
                    directional_derivative_relative_gap=derivative_gap,
                    refined_free_residual=adaptive["free_residual"])
    return results


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--executable", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    result = run(a.executable.resolve())
    a.output.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))

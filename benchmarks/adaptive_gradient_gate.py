#!/usr/bin/env python3
"""Compare energy-only and energy-plus-gradient patch selection."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

from adaptive_optimized_ladder import ROOT, native


def study(executable, directory):
    results = {}
    for physics in ("heat", "elasticity"):
        for dim in (2, 3):
            suffix = "-3d" if dim == 3 else ""
            base = ROOT/f"cases/local-{physics}-adaptive-patch{suffix}.json"
            for gated in (False, True):
                case = json.loads(base.read_text())
                case["optimization"]["iterations"] = 6
                refinement = dict(schedule=[dict(iteration=0, policy="adaptive_energy")],
                                  relative_energy_tolerance=.05)
                if gated:
                    refinement["relative_gradient_tolerance"] = .02
                case["analysis_refinement"] = refinement
                label = f"{physics}-{dim}d-{'gradient' if gated else 'energy'}"
                path, out = directory/(label+".json"), directory/label
                path.write_text(json.dumps(case))
                subprocess.run([sys.executable, str(ROOT/"tools/topd2.py"), "run", str(path),
                                "--backend", "serial", "--executable", str(executable),
                                "--output-dir", str(out)], check=True, stdout=subprocess.DEVNULL,
                               timeout=180)
                prefix = out/case["name"]
                with Path(str(prefix)+".design.csv").open() as stream:
                    design = [float(r["design_value"]) for r in csv.DictReader(stream)]
                with Path(str(prefix)+".csv").open() as stream:
                    history = list(csv.DictReader(stream))
                mesh = case["mesh"]
                request = dict(mesh, **case["material"], **case["load"], design=design,
                               filter_radius=case["optimization"]["filter_radius"])
                reference = native(executable, dict(request, policy="uniform"), physics, directory)
                parents = json.loads(history[-1]["selected_parents"])
                selected = native(executable, dict(request, policy="fixed_patch",
                                                   fixed_parents=parents), physics, directory)
                grad_error = (np.max(abs(np.asarray(selected["gradient"])-reference["gradient"])) /
                              max(1e-30, np.max(abs(np.asarray(reference["gradient"])))))
                energy_error = (reference["compliance"]-selected["compliance"])/reference["compliance"]
                if energy_error > .05+1e-8 or (gated and grad_error > .02+1e-8):
                    raise ValueError("final reference gate failed")
                results[label] = dict(updates=6, selected_parents=len(parents),
                                      total_parents=len(mesh["roles"]),
                                      selected_dofs=selected["degrees_of_freedom"],
                                      uniform_dofs=reference["degrees_of_freedom"],
                                      uniform_compliance=reference["compliance"],
                                      relative_energy_error=energy_error,
                                      relative_gradient_error=float(grad_error),
                                      trial_count=int(history[-1]["energy_trial_count"]))
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temporary:
        result = study(args.executable.resolve(), Path(temporary))
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")

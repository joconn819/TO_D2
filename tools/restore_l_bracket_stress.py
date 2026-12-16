#!/usr/bin/env python3
"""Find a feasible raw L-bracket seed by projected stress descent."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import resource
import subprocess
import tempfile
import time

from case_config import load_case, structured_design_domain_identity


def project(values, gradient, volume_gradient, step, target, lower):
    trial = [x-step*g for x, g in zip(values, gradient)]

    def shifted(multiplier):
        return [max(lower, min(1., x-multiplier*v))
                for x, v in zip(trial, volume_gradient)]

    def volume(x):
        return math.fsum(a*b for a, b in zip(x, volume_gradient))

    if volume(shifted(0.)) <= target:
        return shifted(0.)
    lo, hi = 0., 1.
    while volume(shifted(hi)) > target:
        hi *= 2
        if hi > 1e30:
            raise ValueError("volume projection failed")
    for _ in range(80):
        mid = (lo+hi)/2
        if volume(shifted(mid)) > target:
            lo = mid
        else:
            hi = mid
    return shifted(hi)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--case", required=True, type=Path)
    p.add_argument("--executable", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--trace", required=True, type=Path)
    p.add_argument("--max-steps", type=int, default=60)
    p.add_argument("--time-limit", type=float, default=600.)
    a = p.parse_args()
    case = load_case(a.case)
    if (case["benchmark"] != "l_bracket" or case["dimension"] != 2 or
            case["mesh"]["type"] != "gmsh" or not case["constraints"]):
        p.error("requires a 2D Gmsh stress-constrained L-bracket")
    if not 1 <= a.max_steps <= 200 or not 0 < a.time_limit <= 600:
        p.error("limits must be within 200 steps and 600 seconds")
    m, o, mat, c = (case[k] for k in ("mesh", "optimization", "material", "constraints"))
    c = c[0]
    if c["type"] != "ks_maximum_von_mises_stress" or c.get("aggregation") != "conservative_maximum":
        p.error("requires a conservative maximum von Mises constraint")
    command = [str(a.executable.resolve()), "--gmsh-elasticity-optimize",
               str((a.case.resolve().parent/m["file"]).resolve()),
               "--clamp-boundary-physical-id", str(m["gmsh_clamp_boundary_id"]),
               "--load-boundary-physical-id", str(m["gmsh_load_boundary_id"]),
               "--vertical-resultant", str(case["load"]["vertical_resultant"]),
               "--young-modulus", str(mat["young_modulus"]),
               "--poisson-ratio", str(mat["poisson_ratio"]),
               "--kinematics", case["discretization"]["kinematics"],
               "--volume-fraction", str(o["volume_fraction"]),
               "--filter-radius", str(o["filter_radius"]), "--simp-penalty", str(o["penalty"]),
               "--minimum-density", str(o["minimum_density"]),
               "--minimum-stiffness-ratio", str(o["minimum_stiffness_ratio"]),
               "--iterations", "0", "--backend", "serial",
               "--linear-solver", case["linear_solver"],
               "--ks-stress-upper-bound", str(c["upper_bound"]),
               "--ks-stress-scale", str(c["scale"]),
               "--ks-stress-parameter", str(c["ks_parameter"]),
               "--ks-stress-aggregation", c["aggregation"],
               "--ks-stress-feasible-line-search", "false",
               "--export-raw-design", "true", "--export-initial-gradients", "true"]
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               DEAL_II_NUM_THREADS="1", KOKKOS_NUM_THREADS="1", HWLOC_COMPONENTS="-gl")
    deadline = time.monotonic()+a.time_limit
    history = []

    def limit_memory():
        resource.setrlimit(resource.RLIMIT_AS, (4*1024**3, 4*1024**3))

    with tempfile.TemporaryDirectory() as tmp:
        design_path = Path(tmp)/"design.csv"

        def evaluate(values=None):
            extra = []
            if values is not None:
                with design_path.open("w", newline="") as f:
                    writer = csv.writer(f, lineterminator="\n")
                    writer.writerow(("active_design_index", "design_value"))
                    writer.writerows(enumerate(values))
                extra = ["--initial-design-csv", str(design_path)]
            remaining = deadline-time.monotonic()
            if remaining <= 0:
                raise TimeoutError("restoration time limit")
            result = subprocess.run(command+extra, env=env, capture_output=True,
                                    text=True, timeout=remaining, preexec_fn=limit_memory)
            if result.returncode:
                raise RuntimeError(result.stderr.strip())
            return json.loads(result.stdout)

        current = evaluate()
        for step in range(a.max_steps+1):
            stress = current["final_ks_von_mises_stress"]
            volume = current["final_active_volume_fraction"]
            history.append(dict(step=step, stress=stress, volume=volume))
            if stress <= c["upper_bound"]-1e-5*c["scale"] and volume <= o["volume_fraction"]+1e-9:
                centers = current["final_cell_centers_active_cell_order"]
                raw = current["final_design_active_cell_order"]
                indices = sorted(range(len(raw)), key=lambda i: (round(centers[i][1], 10),
                                                                  round(centers[i][0], 10)))
                identity, _, order = structured_design_domain_identity(case, a.case)
                doc = dict(schema_version=1, dimension=2,
                           effective_subdivisions=m["effective_subdivisions"][:2],
                           design_order=order, design_domain_identity=identity,
                           values=[raw[i] for i in indices])
                a.output.write_text(json.dumps(doc, indent=2)+"\n")
                a.trace.write_text(json.dumps(dict(passed=True, history=history), indent=2)+"\n")
                return
            if step == a.max_steps:
                break
            raw = current["final_design_active_cell_order"]
            gradient = current["initial_design_stress_gradient"]
            vg = current["initial_design_volume_gradient"]
            if not len(raw) == len(gradient) == len(vg) or not max(map(abs, gradient)):
                raise ValueError("invalid stress or volume gradient")
            rate = .02/max(map(abs, gradient))
            target = o["volume_fraction"]*current["active_domain_measure"]*(1-1e-10)
            for _ in range(16):
                candidate = project(raw, gradient, vg, rate, target, o["minimum_density"])
                trial = evaluate(candidate)
                if trial["final_ks_von_mises_stress"] < stress:
                    current = trial
                    break
                rate *= .5
            else:
                break
    a.trace.write_text(json.dumps(dict(passed=False, history=history), indent=2)+"\n")
    raise SystemExit("stress restoration did not reach the bound")


if __name__ == "__main__":
    main()

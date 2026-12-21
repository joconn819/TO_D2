#!/usr/bin/env python3
"""Generate preflighted, bounded large-grid probes for missing scientific pairs."""

import argparse
from itertools import product
import json
from pathlib import Path
import tempfile

from c3_manifest_coverage import CPU_AXES, GRIDS, scientific_pairs
from case_config import CaseConfigError, load_case


ROOT = Path(__file__).resolve().parents[1]


def make_case(physics, dimension, values, index):
    grid = f"{physics}-{dimension}d"
    base = ROOT / "cases/c3-mapping" / f"c3-map-density-{grid}.json"
    case = json.loads(base.read_text(encoding="utf-8"))
    tag = "c3-schedule" if values.get("regularization_schedule") == "continued" else "c3-pair"
    case["name"] = f"{tag}-{grid}-{index:03d}"
    case["optimizer"] = values["optimizer"]
    if grid == "elasticity-2d":
        case.update(operator_representation="matrix_free_cpu", linear_solver="CGMG")
    elif grid == "heat-2d":
        case.update(operator_representation="matrix_free", linear_solver="CG",
                    preconditioner="geometric_multigrid")
    else:
        case.update(operator_representation="matrix_free", linear_solver="CGJacobi")
    case["solver_options"] = {"relative_tolerance": 5e-9, "maximum_iterations": 3000}
    opt = case["optimization"]
    for key in list(opt):
        if key.startswith(("projection_", "regularization_")):
            del opt[key]
    opt.update(iterations=2, change_tolerance=0.0, filter_storage="on_the_fly")
    mapping = values["mapping"]
    if mapping in ("identity", "one_field_sensitivity", "two_field_density"):
        opt["design_filter"] = mapping
    else:
        kind, schedule = mapping.split("_")
        opt.update(design_filter="three_field_projected",
                   projection_mode="single" if kind == "single" else "robust_three_field",
                   projection_beta=1.0 if schedule == "continued" else 8.0,
                   projection_beta_final=8.0,
                   projection_beta_continuation_iterations=2 if schedule == "continued" else 0)
    law, schedule = values["material"].split("_")
    start = (1.0 if law == "SIMP" else 0.0) if schedule in ("linear", "continued") else (
        3.0 if law == "SIMP" else 2.4)
    end = (3.0 if law == "SIMP" else 2.4) if schedule == "continued" else start
    opt.update(material_interpolation=law, penalty=3.0, penalty_final=3.0,
               penalty_continuation_iterations=0, ramp_parameter=2.4,
               ramp_parameter_final=2.4, ramp_parameter_continuation_iterations=0)
    key = "penalty" if law == "SIMP" else "ramp_parameter"
    opt[key] = start
    opt[key + "_final"] = end
    opt[key + "_continuation_iterations"] = 2 if schedule == "continued" else 0
    regularization = values["regularization"]
    if regularization != "none":
        opt.update(regularization_type=regularization, regularization_weight=0.08,
                   regularization_length_scale=opt["filter_radius"] / 2)
        if values.get("regularization_schedule") == "continued":
            opt.update(regularization_weight=0.04, regularization_weight_final=0.08,
                       regularization_continuation_iterations=2)
    if mapping == "identity":
        opt["filter_radius"] = 0.0
    return case


def schedule(coverage, destination, limit):
    destination.mkdir(parents=True, exist_ok=True)
    if any(destination.iterdir()):
        raise ValueError("schedule directory must be empty")
    report = {}
    with tempfile.TemporaryDirectory() as temporary:
        probe = Path(temporary) / "probe.json"
        for (physics, dimension), _ in GRIDS.items():
            grid = f"{physics}_{dimension}d"
            missing = set(coverage[grid]["missing_scientific_pairs"])
            candidates = []
            for selection in product(*CPU_AXES.values()):
                values = dict(zip(CPU_AXES, selection))
                if values["regularization"] == "none":
                    if values["regularization_schedule"] == "continued":
                        continue
                    values["regularization_schedule"] = "none"
                candidates.append((values, set(scientific_pairs(values))))
            selected, rejected = [], []
            while missing and candidates and (not limit or len(selected) < limit):
                index = max(range(len(candidates)),
                            key=lambda i: len(candidates[i][1] & missing))
                values, covered = candidates.pop(index)
                if not covered & missing:
                    break
                case = make_case(physics, dimension, values, len(selected) + 1)
                probe.write_text(json.dumps(case), encoding="utf-8")
                try:
                    load_case(probe)
                except CaseConfigError as error:
                    rejected.append({"values": values, "reason": str(error)})
                    continue
                path = destination / (case["name"] + ".json")
                path.write_text(json.dumps(case, indent=2) + "\n", encoding="utf-8")
                selected.append({"case": path.name, "values": values,
                                 "new_pairs": sorted(covered & missing)})
                missing -= covered
            report[grid] = {"selected": selected, "preflight_rejected": rejected,
                            "remaining": sorted(missing)}
    (destination / "schedule.json").write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coverage", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--limit-per-grid", type=int, default=0)
    args = parser.parse_args()
    if args.limit_per_grid < 0:
        parser.error("--limit-per-grid must be nonnegative")
    schedule(json.loads(args.coverage.read_text(encoding="utf-8")),
             args.destination, args.limit_per_grid)


if __name__ == "__main__":
    main()

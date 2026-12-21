#!/usr/bin/env python3
"""Check geometry, scaling and solid replay on generated 3D boxes."""
import argparse
import copy
import csv
import json
from itertools import product
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "realization"), str(ROOT / "benchmarks")]
from density_grid_3d import read_vtu_density_3d
from extrude import read_ascii_stl, validate_closed_surface


def close(a, b, rel=2e-7, abs_tol=1e-10):
    if not math.isclose(a, b, rel_tol=rel, abs_tol=abs_tol):
        raise AssertionError(f"{a} != {b}")


def run_case(args, root, label, case, mode):
    name = case["name"]
    work = root / label / mode
    work.mkdir(parents=True)
    if case["load"].get("sampled_source"):
        asset = Path(case["load"]["sampled_source"])
        (work / asset).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(ROOT/"cases"/asset, work/asset)
    path = work / "input.json"
    path.write_text(json.dumps(case, indent=2)+"\n")
    command = [sys.executable, str(ROOT/"tools/topd2.py"), "run", str(path),
               "--executable", str(args.executable.resolve()), "--backend", args.backend,
               "--output-dir", str(work), "--density-output", mode]
    completed = subprocess.run(command, capture_output=True, text=True, timeout=90)
    if completed.returncode:
        raise RuntimeError(f"{label} {mode}: {completed.stderr} {completed.stdout}")
    return work / name


def check_heat_variants(args, root, base):
    """Translation must preserve normalized fields and physical material roles."""
    variants = {}
    for name in ("heat-sampled-source-3d", "heat-domain-regions-3d",
                 "heat-mean-temperature-3d", "heat-two-source-cases-3d",
                 "c3-heat-3d-csr", "portable"):
        case = copy.deepcopy(base)
        case["realization"] = {"enabled": False}
        if name == "portable":
            case["operator_representation"] = "matrix_free_portable"
        else:
            original = json.loads((ROOT/"cases"/(name+".json")).read_text())
            if name == "c3-heat-3d-csr":
                case["optimization"] = original["optimization"]
                case["optimization"]["filter_radius"] = .56
            else:
                case = original
                case["mesh"].update(width=3., height=1.5, depth=.75)
        case["optimization"]["iterations"] = 2
        case["optimization"]["change_tolerance"] = 0.
        runs = []
        for label, offset in (("origin", [0., 0., 0.]), ("moved", base["mesh"]["origin"])):
            moved = copy.deepcopy(case)
            moved["mesh"]["origin"] = offset
            for region in moved.get("domain_regions", []):
                for axis, start, size in zip("xyz", offset, (3., 1.5, .75)):
                    bounds = region["bounds"]
                    bounds[axis] = [start + value*size for value in bounds[axis]]
            folder = root/"variants"/name/label
            prefix = run_case(args, folder, "run", moved, "final")
            summary = json.loads(Path(str(prefix)+".optimization.json").read_text())
            field = read_vtu_density_3d(prefix.with_suffix(".vtu"))
            rho = [x for plane in field.density for row in plane for x in row]
            runs.append((summary, rho))
        before, after = runs
        for key in ("initial_objective", "final_objective", "volume_fraction"):
            close(before[0][key], after[0][key])
        if max(abs(a-b) for a, b in zip(before[1], after[1])) > 2e-6:
            raise AssertionError(f"{name} changed density on translation")
        if name == "c3-heat-3d-csr":
            close(after[0]["volume_fraction"], .4, rel=1e-5)
        variants[name] = [{k: run[0][k] for k in ("initial_objective", "final_objective",
                                                  "volume_fraction")} for run in runs]
    return variants


def check(args, root):
    heat = args.physics == "heat"
    name = "heat-volume-to-sink" if heat else "elasticity-cantilever"
    base = json.loads((ROOT / f"cases/{name}-geometry-3d.json").read_text())
    compliance = "thermal_compliance" if heat else "compliance"
    response = "maximum_temperature" if heat else "maximum_displacement"
    column = "objective" if heat else "compliance"
    exponent = 5 if heat else 3
    results = {}
    baseline = None
    for label, scale in (("translated", 1.), ("origin", 1.), ("scaled", 2.)):
        case = json.loads(json.dumps(base))
        mesh = case["mesh"]
        if label == "origin":
            mesh["origin"] = [0., 0., 0.]
        for key in ("width", "height", "depth"):
            mesh[key] *= scale
        case["optimization"]["filter_radius"] *= scale
        prefix = run_case(args, root, label, case, "final")
        def read(suffix):
            return json.loads(Path(str(prefix)+suffix).read_text())
        field = read_vtu_density_3d(prefix.with_suffix(".vtu"))
        dims = [mesh[key] for key in ("width", "height", "depth")]
        rho = [x for plane in field.density for row in plane for x in row]
        for got, expected in zip((*field.origin, *field.dimensions), (*mesh["origin"], *dims)):
            close(got, expected)
        with prefix.with_suffix(".csv").open() as stream:
            history = list(csv.DictReader(stream))
        if len(history) != 4:
            raise AssertionError("expected initial state and three updates")
        with Path(str(prefix)+".linear-solves.csv").open() as stream:
            residual = max(float(r["relative_true_residual"]) for r in csv.DictReader(stream))
        if not 0 <= residual <= 1e-8:
            raise AssertionError("density equilibrium failure")
        summary = read(".optimization.json")
        centers = list(product(*(range(n) for n in (field.nx, field.ny, field.nz))))
        physical = [tuple((i+.5)*h for i, h in zip(index, field.spacing)) for index in centers]
        neighbors = sum(math.dist(a, b) < case["optimization"]["filter_radius"]
                        for a in physical for b in physical)
        if summary["filter_neighbor_count"] != neighbors:
            raise AssertionError("filter did not use physical cell distances")
        solid = read(".reanalysis.json")
        volumes = read(".volumes.json")
        geometry = read(".realization.json")
        mask = Path(str(prefix)+".mask.bin").read_bytes()
        if geometry["mesh"]["origin"] != mesh["origin"] or solid["origin"] != mesh["origin"]:
            raise AssertionError("wrong physical origin")
        if solid["physical_dimensions"] != dims or geometry["mesh"]["physical_dimensions"] != dims:
            raise AssertionError("wrong physical dimensions")
        close(volumes["total_domain"], math.prod(dims))
        close(volumes["total_material"], math.prod(dims)*sum(rho)/len(rho))
        close(sum(rho)/len(rho), .4)
        close(validate_closed_surface(read_ascii_stl(prefix.with_suffix(".stl"))),
              math.prod(dims)*sum(mask)/len(mask))
        if not 0 < sum(mask) < len(mask):
            raise AssertionError("expected a nontrivial retained mask")
        if heat:
            heat_input = math.prod(dims)*sum(mask)/len(mask)
            close(solid["generated_heat"], heat_input)
            close(solid["sink_heat_rate"], heat_input)
            balance = "relative_heat_imbalance"
        else:
            force = -.3*.4*dims[1]*dims[2]
            close(solid["applied_vertical_force"], force)
            close(solid["vertical_support_reaction"], -force)
            balance = "relative_vertical_force_imbalance"
        if not max(solid["relative_free_residual"], solid[balance]) <= 1e-8:
            raise AssertionError("solid equilibrium failure")
        if baseline is None:
            baseline = (history, rho, mask, solid)
            other = run_case(args, root, label, case, "none")
            if other.with_suffix(".vtu").exists():
                raise AssertionError("unexpected density export")
            for suffix in (".mask.bin", ".stl", ".realization.json"):
                if Path(str(prefix)+suffix).read_bytes() != Path(str(other)+suffix).read_bytes():
                    raise AssertionError(f"file and memory extraction disagree for {suffix}")
            close(solid[compliance],
                  json.loads(Path(str(other)+".reanalysis.json").read_text())[compliance])
        old_history, old_rho, old_mask, old_solid = baseline
        if mask != old_mask or max(abs(a-b) for a, b in zip(rho, old_rho)) > 2e-6:
            raise AssertionError("geometry transformation changed design")
        for old, new in zip(old_history, history):
            close(float(new[column]), float(old[column])*scale**exponent)
            close(float(new["volume_fraction"]), float(old["volume_fraction"]))
        close(solid[compliance], old_solid[compliance]*scale**exponent)
        close(solid[response], old_solid[response]*scale**(2 if heat else 1))
        result = dict(origin=mesh["origin"], dimensions=dims, filter_radius=case["optimization"]["filter_radius"],
                      filter_neighbors=summary["filter_neighbor_count"], density_compliance=summary["final_objective"],
                      max_relative_residual=residual, volume_fraction=summary["volume_fraction"],
                      material_volume=volumes["total_material"], solid=solid, field_mean=sum(rho)/len(rho))
        if args.independent:
            import numpy as np
            if heat:
                from heat_volume_to_sink_3d_reference import solve
                residual_keys = ("relative_free_residual", "relative_heat_imbalance")
            else:
                from elasticity_3d_q1_reference import solve
                residual_keys = ("relative_free_residual", "relative_force_imbalance",
                                 "relative_moment_imbalance")
            values = np.array(field.density)
            binary = np.frombuffer(mask, dtype=np.uint8).reshape(values.shape).astype(bool)
            for model, expected, reference in (
                    ("density", summary["final_objective"], solve(case, values)),
                    ("solid", solid[compliance], solve(case, np.ones_like(values), solid_mask=binary))):
                close(reference[compliance], expected, rel=2e-6)
                if heat:
                    close(reference["integrated_generated_heat"],
                          heat_input if model == "solid" else math.prod(dims))
                    if model == "solid":
                        close(reference[response], solid[response])
                else:
                    close(reference["applied_vertical_force"], force)
                if not max(reference[k] for k in residual_keys) <= 1e-8:
                    raise AssertionError("independent equilibrium failure")
                result[model+"_reference"] = reference
        results[label] = result
    if heat and args.independent:
        variants = check_heat_variants(args, root, base)
        (root/"variants.json").write_text(json.dumps(variants, indent=2, allow_nan=False)+"\n")
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--physics", choices=("elasticity", "heat"), default="elasticity")
    parser.add_argument("--backend", choices=("serial", "cuda"), default="serial")
    parser.add_argument("--independent", action="store_true", help="also run NumPy/SciPy Q1 solves")
    parser.add_argument("--output", type=Path)
    options = parser.parse_args()
    if options.output:
        report = check(options, options.output)
        (options.output/"report.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    else:
        with tempfile.TemporaryDirectory() as directory:
            report = check(options, Path(directory))
    print({k: v["density_compliance"] for k, v in report.items()})

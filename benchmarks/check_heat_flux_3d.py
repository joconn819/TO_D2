#!/usr/bin/env python3
"""Replay uniform volumetric and signed surface heating on a generated Q1 box."""

import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist

from heat_volume_to_sink_3d_reference import _density, _mesh, solve
from worst_case_elasticity_2d import oc_update


def replay(case, singles, prefix, fields):
    """Repeat the small fixtures' OC trajectory using independently assembled energies."""
    opt = case["optimization"]
    counts, lengths, _ = _mesh(case)
    if math.prod(counts) > 2048 or case["optimizer"] != "OC":
        raise ValueError("replay is for small OC fixtures only")
    centers = np.indices(counts[::-1])[::-1].reshape(3, -1).T * (np.array(lengths) / counts)
    filt = np.maximum(0, opt["filter_radius"] - cdist(centers, centers))
    filt /= filt.sum(axis=1, keepdims=True)
    design = fields["initial"].ravel()
    weights = [s["load"].get("weight", 1) for s in singles]
    with prefix.with_suffix(".csv").open() as stream:
        history = list(csv.DictReader(stream))
    if len(history) != opt["iterations"] + 1:
        raise ValueError("incomplete fixture history")
    trajectory = []
    for step, row in enumerate(history):
        density = (filt @ design).reshape(fields["initial"].shape)
        refs = [solve(s, density, with_gradient=True) for s in singles]
        values = [r["thermal_compliance"] for r in refs]
        worst = case["load"].get("aggregation") == "worst_case"
        factors = np.eye(len(refs))[np.argmax(values)] if worst else np.array(weights)
        response = float(factors @ values)
        error = abs(response - float(row["objective"])) / response
        if not (error < 1e-7 and abs(density.mean()-float(row["volume_fraction"])) < 1e-8):
            raise ValueError(f"OC step {step} replay failed with relative error {error}")
        trajectory.append(dict(step=step, responses=values, objective=response, relative_error=error))
        if step < opt["iterations"]:
            gradient = sum(w*r["gradient"].ravel() for w, r in zip(factors, refs))
            design = oc_update(design, filt.T @ gradient, filt.sum(axis=0),
                               opt["volume_fraction"], opt["move_limit"])
    delta = float(np.max(np.abs(density-fields["final"])))
    if not delta < 2e-7:
        raise ValueError(f"final field gap {delta}")
    return dict(trajectory=trajectory, final_density_max_error=delta)


def check(case, directory):
    prefix = directory / case["name"]
    summary = json.loads(prefix.with_suffix(".optimization.json").read_text())
    with prefix.with_suffix(".linear-solves.csv").open() as stream:
        residuals = [float(r["relative_true_residual"]) for r in csv.DictReader(stream)]
    if not residuals or not all(0 <= value <= 1e-8 for value in residuals):
        raise ValueError("native solve residual check failed")
    fields = {phase: _density(case, path)[0] for phase, path in
              [("initial", None), ("final", prefix.with_suffix(".vtu"))]}
    spec = case["load"]
    loads = spec.get("cases", [spec])
    responses = summary.get("load_case_responses", [
        {f"{p}_response": summary[f"{p}_objective"] for p in fields}])
    if len(loads) > 1 and spec["aggregation"] != summary["load_case_aggregation"]:
        raise ValueError("aggregation mismatch")
    x, y, z = (case["mesh"][k] for k in ("width", "height", "depth"))
    areas = dict(x_max=y*z, y_min=x*z, y_max=x*z, z_min=x*y, z_max=x*y)
    results = {}
    singles = []
    for load, native in zip(loads, responses, strict=True):
        if load.get("name") != native.get("name") or load.get("weight") != native.get("weight"):
            raise ValueError("load order or weight mismatch")
        if load.get("sampled_source") or load.get("source_regions"):
            raise ValueError("the reference needs uniform volumetric heat")
        name = load.get("name", "single")
        single = dict(case, load=dict(load, sink_patch_3d=load.get("sink_patch", spec["sink_patch_3d"])))
        singles.append(single)
        heat = x*y*z*load["heat_source"] + sum(
            areas[face]*v for face, v in load["boundary_fluxes"].items())
        results[name] = {}
        for phase, field in fields.items():
            ref = solve(single, field)
            value = native[f"{phase}_response"]
            error = abs(ref["thermal_compliance"] - value) / abs(value)
            if not (error <= 2e-6 and ref["relative_free_residual"] <= 1e-9 and
                    math.isclose(ref["sink_heat_rate"], heat, rel_tol=1e-9) and
                    math.isclose(ref["total_heat_input"], heat, rel_tol=1e-12)):
                raise ValueError(f"{name} {phase} response or heat balance failed: {error}, {ref}")
            results[name][phase] = dict(native=value, relative_error=error, **ref)
    for phase in fields:
        values = [r[phase]["thermal_compliance"] for r in results.values()]
        expected = (max(values) if spec.get("aggregation") == "worst_case" else
                    sum(v*l.get("weight", 1) for v, l in zip(values, loads, strict=True)))
        if not math.isclose(expected, summary[f"{phase}_objective"], rel_tol=2e-6):
            raise ValueError(f"{phase} aggregate mismatch")
    if len(residuals) != len(loads)*(case["optimization"]["iterations"]+1):
        raise ValueError("unexpected number of state solves")
    return dict(loads=results, maximum_native_residual=max(residuals), solves=len(residuals),
                replay=replay(case, singles, prefix, fields))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    print(json.dumps(check(json.loads(args.case.read_text()), args.directory), indent=2))

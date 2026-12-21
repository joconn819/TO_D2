#!/usr/bin/env python3
"""Check robust output choices without changing optimization or volume control."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from density_input import read_vtu_density
from density_grid_3d import read_vtu_density_3d

FIELDS = ("eroded", "intermediate", "dilated")
CASES = ("elasticity-cantilever-geometry-2d", "elasticity-cantilever-16x16x32-realization",
         "heat-local-sink-2d-realization", "heat-volume-to-sink-3d-realization")


def check(executable, backend, root, source):
    case = json.loads((ROOT / "cases" / (source + ".json")).read_text())
    dim = case["dimension"]
    name = f"{case['physics']}-{dim}d"
    case.update(name=name, backend=backend, operator_representation="assembled")
    if dim == 3:
        case["mesh"].update(nx=8, ny=4, nz=4)
        if case["physics"] == "elasticity":
            case["load"]["patch"].update(width_y=.5, width_z=.5)
            case["realization"]["attachments"][1]["ranges"] = dict(y=[.25,.75], z=[.25,.75])
    case["optimization"].update(iterations=2, change_tolerance=0., filter_radius=.35,
        design_filter="three_field_projected", projection_mode="robust_three_field",
        projection_threshold_offset=.1, projection_beta=2., projection_beta_final=4.,
        projection_beta_continuation_iterations=2, move_limit=.1)
    case["realization"]["threshold"] = .2 if case["physics"] == "heat" else .005
    results = {}
    densities = {}
    controls = []
    for field in FIELDS:
        case["outputs"]["projection_field"] = field
        case_file = root / f"{name}-{field}.json"
        case_file.write_text(json.dumps(case, indent=2))
        folder = root / name / field
        run = [sys.executable, str(ROOT / "tools/topd2.py"), "run", str(case_file),
               "--executable", str(executable)]
        for mode in ("final", "none"):
            out = folder / mode
            subprocess.run(run + ["--output-dir", str(out), "--density-output", mode],
                           check=True, stdout=subprocess.DEVNULL, timeout=60)
            prefix = out / name
            def read(suffix):
                return json.loads(Path(str(prefix) + suffix).read_text())
            tags = read(".optimization.json")["projection_fields"]
            assert tags == dict(response="eroded", volume_fraction="dilated",
                                regularization="intermediate", gray_fraction=field, density=field)
            assert read(".volumes.json")["projection_field"] == "dilated"
            assert read(".realization.json")["projection_field"] == field
            assert read(".resolved.json")["outputs"]["projection_field"] == field
            assert prefix.with_suffix(".vtu").exists() == (mode == "final")
        for suffix in (".realization.json", ".stl", ".mask.bin" if dim == 3 else ".profile.json"):
            assert (folder/"final"/(name+suffix)).read_bytes() == (folder/"none"/(name+suffix)).read_bytes()
        reader = read_vtu_density if dim == 2 else read_vtu_density_3d
        rho = np.array(reader(folder/"final"/(name+".vtu")).density).ravel()
        densities[field] = rho
        with (folder/"final"/(name+".csv")).open() as stream:
            history = list(csv.DictReader(stream))
        assert len(history) == 3 and float(history[-1]["projection_beta"]) == 4.
        gray = float(np.mean((rho > .1) & (rho < .9)))
        assert abs(gray - float(history[-1]["gray_fraction"])) < 1.e-12
        controls.append([{k: v for k, v in row.items() if k != "gray_fraction"} for row in history])
        geometry = read(".realization.json")["geometry"]
        measure = geometry["area" if dim == 2 else "enclosed_volume"]
        results[field] = dict(mean=float(rho.mean()), gray_fraction=gray, realized_measure=measure)
        if case["physics"] == "heat":
            solid = read(".reanalysis.json")
            assert solid["relative_heat_imbalance"] < 1.e-8
            assert solid["relative_free_residual"] < 1.e-8
            assert abs(measure - float(np.mean(rho >= .2))) < 1.e-10
            results[field].update(heat_imbalance=solid["relative_heat_imbalance"],
                                  solid_compliance=solid["thermal_compliance"])
    mismatch = subprocess.run([sys.executable, str(ROOT / "tools/topd2.py"), "realize",
                               str(root / f"{name}-eroded.json"), "--density-field",
                               str(root/name/"dilated"/"final"/(name + ".vtu")),
                               "--output-dir", str(root/name/"mismatch")],
                              capture_output=True, text=True, timeout=30)
    assert mismatch.returncode and "projection field disagree" in mismatch.stderr
    for rows in controls[1:]:
        for reference, actual in zip(controls[0], rows):
            for key, value in reference.items():
                if value != actual[key]:
                    np.testing.assert_allclose(float(value), float(actual[key]),
                                               rtol=1e-9, atol=1e-11)
    case["outputs"].pop("projection_field")
    default_file = root / f"{name}-default.json"
    default_file.write_text(json.dumps(case))
    default_dir = root / name / "default"
    subprocess.run([sys.executable, str(ROOT / "tools/topd2.py"), "run", str(default_file),
                    "--executable", str(executable), "--output-dir", str(default_dir),
                    "--no-realization"], check=True, stdout=subprocess.DEVNULL, timeout=60)
    default_density = np.array(reader(default_dir/(name+".vtu")).density).ravel()
    np.testing.assert_allclose(default_density, densities["intermediate"], rtol=0, atol=1e-7)
    # Invert the nominal projection then independently evaluate both offset fields.
    t = np.tanh(2.)
    raw = .5 + np.arctanh((2*densities["intermediate"]-1)*t)/4.
    errors = []
    for field, threshold in (("eroded", .6), ("dilated", .4)):
        left = np.tanh(4*threshold)
        expected = (left+np.tanh(4*(raw-threshold))) / (left+np.tanh(4*(1-threshold)))
        errors.append(float(np.max(np.abs(expected-densities[field]))))
    assert max(errors) < 3.e-7
    if case["physics"] == "heat":
        assert (results["eroded"]["realized_measure"] <
                results["intermediate"]["realized_measure"] <
                results["dilated"]["realized_measure"])
    assert results["eroded"]["mean"] < results["intermediate"]["mean"] < results["dilated"]["mean"]
    assert abs(float(controls[0][-1]["volume_fraction"])-results["dilated"]["mean"]) < 1.e-7
    return dict(name=name, fields=results, max_projection_error=max(errors),
                history_except_grayness_within_tolerance=True, default_intermediate_verified=True,
                mismatched_replay_rejected=True, saved_and_memory_geometry_identical=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True, type=Path)
    parser.add_argument("--backend", choices=("serial", "cuda"), default="serial")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        print(json.dumps([check(args.executable.resolve(), args.backend, Path(tmp), source)
                          for source in CASES], indent=2))

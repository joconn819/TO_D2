#!/usr/bin/env python3
"""Translation, similarity and independent Q1 checks for two generated 2D cases."""
import argparse
import copy
import json
import math
from pathlib import Path
import subprocess
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT/"benchmarks"), str(ROOT/"realization"), str(ROOT/"tools")]
from case_config import load_case
from case_explanation import explain_model
from check_geometry_outputs import check
from density_input import read_vtu_density
from mbb_full_q1_reference import _local_stiffness


def close(a, b):
    if not math.isclose(a, b, rel_tol=2e-6, abs_tol=1e-10):
        raise AssertionError(f"{a} != {b}")


def reference(case, density, solid):
    """Assemble the small fixtures directly, omitting inactive nodes in the solid."""
    heat = case["physics"] == "heat"
    ny, nx = density.shape
    hx, hy = case["mesh"]["width"]/nx, case["mesh"]["height"]/ny
    components = 1 if heat else 2
    count = (ny+1)*(nx+1)*components
    if count > 512:
        raise ValueError("dense reference is for the small geometry fixtures only")
    matrix = np.zeros((count, count))
    rhs = np.zeros(count)
    if heat:
        close(hx, hy)
        # Q1 Laplacian on a square in counterclockwise node order.
        element = np.array([[4,-1,-2,-1], [-1,4,-1,-2],
                            [-2,-1,4,-1], [-1,-2,-1,4]])/6
        # The middle two of eight left edges share three Dirichlet nodes.
        assert ny == 8 and case["load"]["sink"] == {"center_y": .5, "width_y": .25}
        fixed = [j*(nx+1) for j in (3, 4, 5)]
    else:
        element = _local_stiffness(hx, hy, 1., .3, 1.)
        fixed = [2*j*(nx+1) for j in range(ny+1)] + [count-1]
        rhs[1] = -1.
    floor = .001 if heat else case["optimization"]["minimum_stiffness_ratio"]
    for j, row in enumerate(density):
        for i, value in enumerate(row):
            if solid and not value:
                continue
            n = j*(nx+1)+i
            nodes = [n, n+1, n+nx+2, n+nx+1]
            dofs = [components*k+c for k in nodes for c in range(components)]
            matrix[np.ix_(dofs, dofs)] += (floor + (1-floor)*value**3)*element
            if heat:
                rhs[dofs] += hx*hy/4
    free = matrix.diagonal() > 0
    free[fixed] = False
    state = np.zeros(count)
    state[free] = np.linalg.solve(matrix[np.ix_(free, free)], rhs[free])
    residual = matrix @ state - rhs
    imbalance = abs(sum(residual[components-1::components])+sum(rhs[components-1::components]))
    error = float(np.linalg.norm(residual[free]))
    if max(imbalance, error) > 1e-8:
        raise AssertionError("independent Q1 equilibrium failure")
    return dict(compliance=float(rhs @ state), free_residual=error, imbalance=float(imbalance))


def run(args, source):
    base = json.loads((ROOT/"cases"/(source+".json")).read_text())
    heat = base["physics"] == "heat"
    results = {}
    for label, scale in (("translated", 1.), ("origin", 1.), ("doubled", 2.)):
        case = copy.deepcopy(base)
        directory = args.output/source/label
        directory.mkdir(parents=True)
        if label == "origin":
            case["mesh"]["origin"] = [0., 0.]
        for extent in ("width", "height"):
            case["mesh"][extent] *= scale
        case["optimization"]["filter_radius"] *= scale
        path = directory/"input.json"
        path.write_text(json.dumps(case, indent=2)+"\n")
        model = explain_model(load_case(path))
        tags = model["physical_geometry"]
        x, y = case["mesh"]["origin"]
        if heat:
            sink = tags["loads"][0]["sinks"][0]
            assert sink == {"x": x, "requested_ranges": {"y": [y+.75*scale, y+1.25*scale]},
                            "face_cell_indices_inclusive": {"y": [3, 4]}}
        else:
            assert model["selected"]["kinematics"] == "plane_stress"
            assert tags["boundary_conditions"] == {
                "horizontal_support_x": x, "point_load": [x, y],
                "vertical_roller": [x+4*scale, y+1.5*scale]}
        command = [sys.executable, str(ROOT/"tools/topd2.py"), "run", str(path),
                   "--backend", args.backend, "--executable", str(args.executable.resolve()),
                   "--output-dir", str(directory)]
        result = subprocess.run(command, capture_output=True, text=True, timeout=90)
        if result.returncode:
            raise RuntimeError(result.stderr + result.stdout)
        prefix = directory/source
        check(prefix, path)

        def read(suffix):
            return json.loads(Path(str(prefix)+suffix).read_text())

        values = np.array(read_vtu_density(prefix.with_suffix(".vtu")).density)
        mask = np.array(read(".profile.json")["mask"], dtype=float)
        optimization = read(".optimization.json")
        analysis = read(".reanalysis.json")
        objective = optimization["final_objective"]
        sharp = analysis["thermal_compliance" if heat else "compliance"]
        density_reference = reference(case, values, False)
        solid_reference = reference(case, mask, True)
        close(objective, density_reference["compliance"])
        close(sharp, solid_reference["compliance"])
        if label == "translated":
            original = values, mask, objective, sharp
        old_values, old_mask, initial, initial_sharp = original
        np.testing.assert_allclose(old_values, values, rtol=0., atol=2e-6)
        np.testing.assert_array_equal(old_mask, mask)
        factor = scale**4 if heat else 1.
        close(objective, initial*factor)
        close(sharp, initial_sharp*factor)
        neighbors = sum(math.hypot((i-k)*tags["cell_spacing"]["x"],
                                   (j-l)*tags["cell_spacing"]["y"]) <
                        case["optimization"]["filter_radius"]
                        for j, i in np.ndindex(values.shape) for l, k in np.ndindex(values.shape))
        assert neighbors == optimization["filter_neighbor_count"]
        results[label] = dict(geometry=tags, density_compliance=objective,
                              density_reference=density_reference, solid_reference=solid_reference,
                              solid=analysis, filter_neighbors=neighbors,
                              volume_fraction=optimization["volume_fraction"],
                              retained_fraction=float(mask.mean()))
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--backend", choices=("serial", "cuda"), default="serial")
    args = parser.parse_args()
    report = {name: run(args, name) for name in
              ("mbb-half-geometry-2d", "heat-center-sink-geometry-2d")}
    (args.output/"report.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")

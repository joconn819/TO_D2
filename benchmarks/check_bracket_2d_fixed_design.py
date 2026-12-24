#!/usr/bin/env python3
"""Check a saved 2D bracket design and its filtered gradients on both builds."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from l_bracket_stress_optimization import density_filter
from l_bracket_stress_reference import LBracket

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("design", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--serial", required=True)
    parser.add_argument("--cuda", required=True)
    args = parser.parse_args()
    model = LBracket(20)
    raw = np.array(json.loads(args.design.read_text())["values"])
    if raw.shape != (len(model.origins),):
        raise ValueError("expected one raw design value per active cell")
    _, h = density_filter(model, 20, 0)
    reference, stress, compliance = model.evaluate(h @ raw, measure="maximum_principal")
    expected_stress = h.T @ stress
    expected_compliance = h.T @ compliance
    args.output.mkdir(parents=True, exist_ok=True)
    results = {}
    native_gradients = {}
    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp) / "design.csv"
        with path.open("w") as stream:
            stream.write("active_design_index,design_value\n")
            for i, value in enumerate(raw):
                stream.write(f"{i},{value:.17g}\n")
        for backend in ("serial", "cuda"):
            command = [getattr(args, backend), "--gmsh-elasticity-optimize",
                       str(ROOT / "cases/meshes/l-bracket-20x20.msh"),
                       "--clamp-boundary-physical-id", "1", "--load-boundary-physical-id", "2",
                       "--vertical-resultant", "-1", "--young-modulus", "1",
                       "--poisson-ratio", ".25", "--kinematics", "plane_stress",
                       "--volume-fraction", ".4", "--filter-radius", ".075",
                       "--minimum-stiffness-ratio", ".001", "--iterations", "0",
                       "--backend", backend, "--linear-solver", "CGJacobi",
                       "--operator-representation", "matrix_free", "--solver-tolerance", "1e-12",
                       "--solver-max-iterations", "4000", "--ks-stress-upper-bound", "31.10341468019609",
                       "--ks-stress-scale", "25", "--ks-stress-parameter", "2",
                       "--ks-stress-measure", "maximum_principal",
                       "--ks-stress-aggregation", "conservative_maximum",
                       "--initial-design-csv", str(path), "--initial-design-structured-order", "true",
                       "--export-initial-gradients", "true"]
            native = json.loads(subprocess.check_output(command, text=True, timeout=60))
            centers = np.asarray(native["final_cell_centers_active_cell_order"])
            indices = {tuple(origin): i for i, origin in enumerate(model.origins)}
            order = [indices[tuple(np.floor(c * 20).astype(int))] for c in centers]
            inverse = np.argsort(order)
            ds = np.asarray(native["initial_design_stress_gradient"])[inverse]
            dc = np.asarray(native["initial_design_objective_gradient"])[inverse]
            native_gradients[backend] = (ds, dc)
            def relative(a, b):
                return float(np.linalg.norm(a-b) / max(np.linalg.norm(b), 1e-12))
            shift = np.log(model.sample.sum()) / 2
            results[backend] = dict(
                compliance_relative=relative(native["initial_compliance"], reference["compliance"]),
                ks_relative=relative(native["initial_ks_maximum_principal_stress"], reference["ks"]+shift),
                stress_gradient_relative=relative(ds, expected_stress),
                compliance_gradient_relative=relative(dc, expected_compliance))
    results["backend_gradient_relative"] = {
        "stress": relative(native_gradients["cuda"][0], native_gradients["serial"][0]),
        "compliance": relative(native_gradients["cuda"][1], native_gradients["serial"][1])}
    with (args.output / "gradients.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["x_cell", "y_cell", "raw_design", "reference_stress", "serial_stress",
                         "cuda_stress", "reference_compliance", "serial_compliance", "cuda_compliance"])
        for i, (x, y) in enumerate(model.origins):
            writer.writerow([x, y, raw[i], expected_stress[i], native_gradients["serial"][0][i],
                             native_gradients["cuda"][0][i], expected_compliance[i],
                             native_gradients["serial"][1][i], native_gradients["cuda"][1][i]])
    (args.output / "audit.json").write_text(json.dumps(results, indent=2)+"\n")
    print(json.dumps(results, indent=2))
    if not all(np.isfinite(v) and v < 1e-6 for backend in ("serial", "cuda")
               for v in results[backend].values()):
        raise SystemExit("fixed-design reference tolerance failed")


if __name__ == "__main__":
    main()

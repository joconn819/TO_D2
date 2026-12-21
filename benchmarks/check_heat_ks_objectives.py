#!/usr/bin/env python3
"""Verify 2D and 3D heat KS objective cases against independent Q1 solves."""
import argparse
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np

from heat_ks_objective_reference import evaluate
from heat_l_shaped_ks_reference import read_vtu_cell_density

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from density_grid_3d import read_vtu_density_3d  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True)
    parser.add_argument("--backend", choices=("serial", "cuda"), default="serial")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    report = {}
    for dim, counts in ((2, (8, 8)), (3, (4, 4, 4))):
        name = f"heat-ks-objective-{dim}d"
        case = json.loads((ROOT / "cases" / (name + ".json")).read_text())
        case["backend"] = args.backend
        with tempfile.TemporaryDirectory() as tmp:
            case_path = Path(tmp) / "case.json"
            case_path.write_text(json.dumps(case))
            result = json.loads(subprocess.check_output([
                sys.executable, str(ROOT / "tools/topd2.py"), "run", str(case_path),
                "--executable", args.executable, "--output-dir", tmp
            ], text=True))
            prefix = Path(tmp) / name
            vtu = Path(str(prefix) + ".vtu")
            if dim == 2:
                cells = read_vtu_cell_density(vtu)
                density = np.array([cells[(i,j)] for j in range(8) for i in range(8)])
            else:
                density = np.asarray(read_vtu_density_3d(vtu).density).ravel()
            initial, _, _ = evaluate(counts, np.full(density.size, .4))
            final, gradient, residual = evaluate(counts, density)
            direction = np.cos(np.arange(density.size)*.37)
            step = 1e-6
            plus, _, _ = evaluate(counts, density+step*direction)
            minus, _, _ = evaluate(counts, density-step*direction)
            fd = (plus-minus)/(2*step)
            derivative = float(gradient @ direction)
            fd_error = abs(fd-derivative)/max(1., abs(fd))
            initial_error = abs(initial-result["initial_objective"])
            final_error = abs(final-result["final_objective"])
            if (initial_error > 1e-6 or final_error > 1e-5 or residual > 1e-8 or
                    fd_error > 2e-5 or final >= initial):
                raise SystemExit(f"{dim}D heat KS verification failed: {result}, {final}")
            report[f"{dim}d"] = dict(initial_ks=initial, final_ks=final,
                                     initial_error=initial_error, final_error=final_error,
                                     directional_error=fd_error, residual=residual,
                                     volume_fraction=result["volume_fraction"])
            for suffix in (".vtu", ".csv"):
                target = args.output / (name+suffix)
                shutil.copyfile(str(prefix)+suffix, target)
                if suffix == ".vtu":
                    target.write_text("\n".join(line.rstrip() for line in
                                                target.read_text().splitlines()) + "\n")
    (args.output / "verification.json").write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()

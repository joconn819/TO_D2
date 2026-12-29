#!/usr/bin/env python3
"""Check fixed phase-field quasi-Newton stopping and raw design output."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def main(executable, backend):
    with tempfile.TemporaryDirectory(prefix="phase-quasi-2d-") as directory:
        root = Path(directory)
        for physics in ("heat", "elasticity"):
            name = f"c3-phase-quasi-{physics}-2d"
            case = json.loads((ROOT/"cases"/f"{name}.json").read_text())
            case["mesh"].update(nx=16, ny=8)
            if physics == "elasticity" and backend == "cuda":
                case.update(linear_solver="CGJacobi", operator_representation="matrix_free")
            path = root/f"{name}.json"
            path.write_text(json.dumps(case))
            subprocess.run([sys.executable, str(ROOT/"tools/topd2.py"), "run", str(path),
                            "--backend", backend, "--executable", executable,
                            "--output-dir", str(root), "--no-realization"],
                           check=True, stdout=subprocess.DEVNULL, timeout=180)
            prefix = root/name
            summary = json.loads(prefix.with_suffix(".optimization.json").read_text())
            with prefix.with_suffix(".csv").open() as stream:
                history = list(csv.DictReader(stream))
            with prefix.with_suffix(".design.csv").open() as stream:
                design = list(csv.DictReader(stream))
            assert summary["stop_reason"] == "change_tolerance", summary
            assert float(history[-1]["max_design_change"]) <= .01
            assert abs(summary["volume_fraction"]-.4) < 1e-8
            assert summary["final_objective"] < summary["initial_objective"]
            values = [float(row["objective" if physics == "heat" else "compliance"])
                      for row in history]
            assert all(b <= a+1e-8*max(1., abs(a)) for a, b in zip(values, values[1:]))
            assert len(design) == 16*8


if __name__ == "__main__":
    main(*sys.argv[1:])

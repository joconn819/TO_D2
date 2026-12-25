#!/usr/bin/env python3
"""Exercise the fixed projected phase-field spectral path on a small grid."""
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def main(executable, backend, method="spectral"):
    name = ("c3-projected-spectral-phase-3d-pilot" if method == "spectral"
            else "c3-projected-quasi-phase-3d-pilot")
    with tempfile.TemporaryDirectory(prefix="projected-spectral-phase-") as directory:
        subprocess.run([
            sys.executable, str(ROOT / "tools/topd2.py"), "run",
            str(ROOT / "cases" / (name + ".json")),
            "--backend", backend, "--executable", executable,
            "--output-dir", directory, "--no-realization",
        ], check=True, timeout=180, stdout=subprocess.DEVNULL, env=os.environ.copy())
        prefix = Path(directory) / name
        summary = json.loads(prefix.with_suffix(".optimization.json").read_text())
        with prefix.with_suffix(".csv").open() as stream:
            history = list(csv.DictReader(stream))
        with prefix.with_suffix(".linear-solves.csv").open() as stream:
            solves = list(csv.DictReader(stream))
        design = json.loads(prefix.with_suffix(".design.json").read_text())
        assert summary["stop_reason"] in (
            ("change_tolerance",) if method == "spectral" else
            ("change_tolerance", "iteration_limit")), summary
        assert 0 < summary["iterations"] <= 60
        if summary["stop_reason"] == "change_tolerance":
            assert float(history[-1]["max_design_change"]) <= .01
        assert abs(summary["volume_fraction"]-.4) < 1e-8
        assert summary["final_objective"] < summary["initial_objective"]
        assert len(design["values"]) == 16*8*8
        assert solves and max(float(s["relative_true_residual"]) for s in solves) <= 1.1e-8


if __name__ == "__main__":
    main(*sys.argv[1:])

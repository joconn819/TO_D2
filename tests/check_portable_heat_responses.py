#!/usr/bin/env python3
"""Compare portable and host matrix-free heat response optimization."""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def read_rows(directory, name, suffix):
    with (directory / f"{name}{suffix}.csv").open(newline="") as stream:
        return list(csv.DictReader(stream))


def check(executable, backend):
    results = {}
    env = {**os.environ, "OMP_NUM_THREADS": "1", "DEAL_II_NUM_THREADS": "1",
           "OPENBLAS_NUM_THREADS": "1", "KOKKOS_NUM_THREADS": "1"}
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        for dimension, name in ((2, "heat-mean-temperature-constraint-2d"),
                                (3, "heat-mean-temperature-3d")):
            case = json.loads((ROOT / "cases" / f"{name}.json").read_text())
            case["optimization"]["iterations"] = 2
            outputs = []
            for operator in ("matrix_free", "matrix_free_portable"):
                case["operator_representation"] = operator
                path = root / f"{dimension}-{operator}.json"
                path.write_text(json.dumps(case))
                output = root / f"{dimension}-{operator}"
                subprocess.run([sys.executable, str(ROOT / "tools/topd2.py"),
                                "run", str(path), "--executable", str(executable),
                                "--backend", backend, "--output-dir", str(output)],
                               check=True, env=env, stdout=subprocess.DEVNULL)
                outputs.append(output)
            histories = [read_rows(p, name, "") for p in outputs]
            designs = [read_rows(p, name, ".design") for p in outputs]
            if len(histories[0]) != 3 or len(histories[1]) != 3 or not designs[0] or len(designs[0]) != len(designs[1]):
                raise ValueError("unexpected output dimensions")
            objective = max(abs(float(a["objective"])-float(b["objective"])) /
                            max(1., abs(float(a["objective"])))
                            for a, b in zip(*histories))
            design = max(abs(float(a["design_value"])-float(b["design_value"]))
                         for a, b in zip(*designs))
            if objective > 1e-6 or design > 1e-6:
                raise ValueError(f"{dimension}D response mismatch")
            results[f"{dimension}d"] = {"objective_gap": objective, "design_gap": design}
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--backend", choices=("serial", "cuda"), required=True)
    args = parser.parse_args()
    print(json.dumps(check(args.executable.resolve(), args.backend), indent=2))

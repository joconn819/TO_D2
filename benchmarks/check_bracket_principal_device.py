"""Compare bounded portable principal-stress brackets against Serial."""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def run(serial, cuda, directory):
    directory.mkdir(parents=True, exist_ok=True)
    summary = {}
    for mode in ("maximum", "minimum"):
        case = json.loads((ROOT / f"cases/l-bracket-3d-{mode}-principal-pilot.json").read_text())
        case.update(linear_solver="CGJacobi", operator_representation="matrix_free")
        case["optimization"]["iterations"] = 2
        path = directory / f"{mode}.json"
        path.write_text(json.dumps(case, indent=2)+"\n")
        histories = []
        for backend, executable in (("serial", serial), ("cuda", cuda)):
            folder = directory / f"{mode}-{backend}"
            folder.mkdir(exist_ok=True)
            env = dict(os.environ, TOPD2_ELASTICITY_COLORING="1")
            with (folder/"run.log").open("w") as log:
                subprocess.run([sys.executable, ROOT/"tools/topd2.py", "run", path,
                                "--executable", executable, "--backend", backend,
                                "--output-dir", folder], stdout=log, env=env, check=True, timeout=300)
            with next(folder.glob("*.history.csv")).open() as stream:
                histories.append(list(csv.DictReader(stream)))
        a, b = histories
        if len(a) != len(b) or len(a) < 3 or a[0].keys() != b[0].keys():
            raise ValueError("incompatible histories")
        gaps = {key: max(abs(float(x[key])-float(y[key]))/max(1., abs(float(x[key])))
                         for x, y in zip(a, b)) for key in a[0]}
        if max(gaps.values()) >= 1e-6:
            raise ValueError(f"{mode} history mismatch {gaps}")
        summary[mode] = gaps
    (directory/"comparison.json").write_text(json.dumps(summary, indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("serial", "cuda", "directory"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    run(args.serial.resolve(), args.cuda.resolve(), args.directory.resolve())

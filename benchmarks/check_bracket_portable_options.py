"""Compare supported portable bracket options on bounded optimization runs."""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def run(executable, backend, directory):
    directory.mkdir(parents=True, exist_ok=True)
    summary = {}
    for dimension, template in ((2, "l-bracket-20x20-portable-ks-stress"),
                                (3, "l-bracket-3d-portable-ks-stress")):
        base = json.loads((ROOT / "cases" / (template+".json")).read_text())
        variants = ([("cg", {"linear_solver": "CG"}),
                     ("portable", {"operator_representation": "matrix_free_portable"})]
                    if dimension == 2 else [])
        for label, overrides in [("baseline", {})]+variants:
            case = dict(base, **overrides)
            name = f"{dimension}d-{label}"
            case["name"] = name
            folder = directory/name
            folder.mkdir(exist_ok=True)
            path = folder/"case.json"
            # Resolve the mesh relative to its original case directory.
            if dimension == 2:
                case["mesh"] = dict(case["mesh"], file=os.path.relpath(ROOT/"cases"/case["mesh"]["file"], folder))
            path.write_text(json.dumps(case, indent=2)+"\n")
            with (folder/"run.log").open("w") as log:
                subprocess.run([sys.executable, ROOT/"tools/topd2.py", "run", path,
                                "--backend", backend, "--executable", executable,
                                "--output-dir", folder], stdout=log, check=True, timeout=300)
            with (folder/(name+".history.csv")).open() as stream:
                history = list(csv.DictReader(stream))
            assert len(history) >= 2
            values = {key: float(value) for key, value in history[-1].items()}
            summary[name] = values
        baseline = summary[f"{dimension}d-baseline"]
        for label, _ in variants:
            values = summary[f"{dimension}d-{label}"]
            if label != "plane_strain":
                for key in ("compliance", "ks_von_mises_stress", "volume_fraction"):
                    assert abs(values[key]-baseline[key]) <= 1e-5*max(1., abs(baseline[key])), (name,key)
    (directory/"summary.json").write_text(json.dumps(summary, indent=2)+"\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("executable", type=Path)
    p.add_argument("backend", choices=("serial", "cuda"))
    p.add_argument("directory", type=Path)
    a = p.parse_args()
    run(a.executable.resolve(), a.backend, a.directory.resolve())

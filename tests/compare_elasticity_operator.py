"""Compare a portable optimization with an assembled control on the same case."""
import csv
import json
from pathlib import Path
import subprocess
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def compare(case, directory, executable, backend, density, read_density):
    control = json.loads(json.dumps(case))
    control["operator_representation"] = "assembled"
    control["name"] = "assembled-control"
    control.pop("realization", None)
    path = Path(directory) / "assembled-control.json"
    path.write_text(json.dumps(control))
    output = Path(directory) / "assembled-output"
    subprocess.run([sys.executable, str(ROOT / "tools/topd2.py"), "run", str(path),
                    "--executable", str(executable), "--backend", backend,
                    "--output-dir", str(output)], check=True, stdout=subprocess.DEVNULL)
    reference = np.asarray(read_density(output / "assembled-control.vtu", control))
    difference = float(np.max(np.abs(reference - np.asarray(density))))
    assert difference < 2e-6, difference
    with (output / "assembled-control.csv").open() as stream:
        compliance = float(list(csv.DictReader(stream))[-1]["compliance"])
    return difference, compliance

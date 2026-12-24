#!/usr/bin/env python3
"""Check consistency of the archived 3D bracket KS run and its audit."""
import csv
import io
import json
from pathlib import Path
import tarfile

ROOT = Path(__file__).resolve().parents[1]
DIRECTORY = ROOT / "docs/assets/data/bracket-ks-20261224"


def check(directory=DIRECTORY):
    audit = json.loads((directory / "audit.json").read_text())
    with tarfile.open(directory / "optimization.tar.gz", "r:gz") as archive:
        def read(name):
            stream = archive.extractfile(name)
            if stream is None:
                raise ValueError(f"missing archive member {name}")
            return stream.read().decode("utf-8")

        case = json.loads(read("case.json"))
        history = list(csv.DictReader(io.StringIO(read("history.csv"))))
        density = list(csv.DictReader(io.StringIO(read("density.csv"))))
        nx, ny, nz = audit["grid"]
        if [case["mesh"][k] for k in ("nx", "ny", "nz")] != [nx, ny, nz]:
            raise ValueError("case grid differs from audit")
        if len(history) != audit["history_rows"] or len(density) != nx*ny*nz*16//25:
            raise ValueError("archive row counts differ")
        if [int(row["iteration"]) for row in history] != list(range(len(history))):
            raise ValueError("history is not consecutive")
        if any(not 0 <= float(row["density"]) <= 1 for row in density):
            raise ValueError("invalid physical density")
        if abs(float(history[-1]["ks_von_mises_stress"])-audit["case_ks"]) > 1e-8:
            raise ValueError("final KS differs from audit")
        if max(float(row["volume_fraction"]) for row in history) > .40001:
            raise ValueError("volume limit exceeded")
        if audit["sampled_maximum"] > audit["stress_bound"] or audit["ks_relative_gap"] > 1e-8:
            raise ValueError("independent stress audit failed")
    return len(history), len(density)


if __name__ == "__main__":
    print("history and density rows", *check())

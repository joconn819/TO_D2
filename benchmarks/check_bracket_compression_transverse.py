"""Audit independently solved compression and transverse bracket responses."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from audit_gmsh_scoped_q1 import audit_field
from audit_scoped_bracket_3d import audit as audit_3d


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def audit(prefix, case):
    summary = json.loads(Path(str(prefix)+".optimization.json").read_text())
    if case["dimension"] == 3:
        result, density = audit_3d(prefix, case)
    else:
        centers = rows(Path(str(prefix)+".cell-centers.csv"))
        density = np.array([float(r["density"]) for r in rows(Path(str(prefix)+".density.csv"))])
        loads = {c["name"]: c["resultant"] for c in case["load"]["cases"]}
        point = case["constraints"][1]["point"]
        result = audit_field(centers, density, summary, loads["compression"],
                             loads["transverse"], (round(point["x"]*20), round(point["y"]*20)))
    records = rows(Path(str(prefix)+".response-constraints.csv"))
    for record in records:
        constraint = next(c for c in case["constraints"] if c["type"] == record["type"])
        assert record["load_case"] == constraint["load_case"]
        residual = (float(record["value"])-constraint["upper_bound"])/constraint["scale"]
        assert abs(residual-float(record["normalized_residual"])) < 1e-10
        assert residual <= 1e-6
    return result, density


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("prefixes", type=Path, nargs="+")
    args = parser.parse_args()
    results = [audit(p, json.loads(args.case.read_text())) for p in args.prefixes]
    report = {"audits": [r[0] for r in results]}
    if len(results) == 2:
        gap = float(np.max(abs(results[0][1]-results[1][1])))
        assert gap < 1e-6, gap
        report["maximum_density_difference"] = gap
    print(json.dumps(report, indent=2))
